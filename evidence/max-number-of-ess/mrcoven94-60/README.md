# Finite ESS bounds for 58 strategies

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess), let $U_{58}$ denote the maximum number of evolutionarily stable strategies in a symmetric game with a rational symmetric payoff matrix of order 58. We prove

$$14{,}595{,}339{,}056\le U_{58}\le 3{,}354{,}536{,}758{,}130{,}122.$$

The lower endpoint is the exact ESS count for one integer matrix and satisfies $14{,}595{,}339{,}056^{24}>15{,}120^{58}$. The upper endpoint is **88.84 percent below** $\binom{58}{29}=30{,}067{,}266{,}499{,}541{,}040$, rounded to two decimal places. It applies to every real symmetric matrix, including inactive payoff ties. The exact optimum remains open.

The construction uses column-dependent pair costs and cell bonuses. They allow the same pair of rows to behave differently in columns with different available alternatives. We certify all placements by proving an integer error bound on the payoff comparisons. The upper proof uses ordered families, forbidden pairs and a sign restriction on triples at depths 26 through 30.

For a symmetric payoff matrix, strict local maximality is equivalent to evolutionary stability, including at ties. In a feasible unit direction $v$ from $x$, the payoff change is $2t v^TAx+t^2v^TAv$. The ESS comparison with mutants on the ray requires $v^TAx\le0$ and, in case of equality, $v^TAv<0$. These conditions are necessary for a strict maximum. They also suffice uniformly in $v$. The feasible unit directions form a compact set, defined in the unit sphere by zero coordinate sum and nonnegative entries off the support. Near the directions of equality the quadratic coefficient stays negative. On the compact remainder the linear coefficient is bounded away from zero on the negative side, and the quadratic coefficient is bounded above.

## An integer matrix with exactly 14,595,339,056 ESSs

There are five rows numbered 0 through 4. Each of nineteen labeled columns has a mask $z$ whose set bits $2^i$ specify the retained rows $i$. Expand the following table in order, using the given multiplicities. The entries of $h_z$ refer to the unordered pairs of retained rows in lexicographic order, smaller row first. The entries of $J_z$ refer to all five rows, with zeros at unused positions.

```python
D = (252434, 252434, -460066, 35283, -80085)
DATA = {
    7: (2, (17310349, 15172849, 16095717), (1000000, 1000000, 820000, 0, 0)),
    13: (3, (15770000, 16550349, 16692849), (1000000, 0, 1000000, 1000000, 0)),
    14: (2, (14250000, 15030349, 15552849), (0, 1000000, 917143, 977143, 0)),
    21: (2, (14898033, 15447684, 18321434), (1000000, 0, 834464, 0, 838750)),
    22: (3, (18077151, 18294283, 19000000), (0, 881429, 1000000, 0, 968571)),
    25: (3, (17256066, 17371434, 17154283), (962857, 0, 0, 1000000, 1000000)),
    26: (3, (17717500, 17371434, 17154283), (0, 961429, 0, 1000000, 1000000)),
    27: (1, (17283217, 17256066, 17371434, 17717500, 17371434, 17154283), (962857, 961429, 0, 1000000, 1000000)),
}
```

Write $d$ for the tuple `D`. Put

$$L=10^{15},\quad E=10^{42},\quad M=19LE^2,\quad
u_i=\frac{M}{19L}(3L-4d_i).$$

For a column of type $z$, put $P^z_{ii}=0$ and $P^z_{ij}=P^z_{ji}=L+5h_z(i,j)$ for retained $i<j$. Set $v_{ic}=u_i+J_{z_c,i}$ where $z_c$ is the mask of column $c$. Order cells by column, then row. With brackets denoting indicators, define

$$A_{(i,c),(j,b)}=v_{ic}+v_{jb}-M[i=j]-M[c=b]-[c=b]P^{z_c}_{ij}.$$

The last term is evaluated only for equal columns. The verifier constructs all entries and checks symmetry, integrality and dimension. Every off-diagonal pair cost lies strictly between zero and $2L$, and $|J_{z,i}|<L$.

### Why the supports are trees

For a distribution $x$ let $R,C$ be its row and column sums. Define $T_i=(19L/5-4d_i)/(19L)$ and $D_c^*=1/19$. Both targets sum to one. Write $J$ for the bonus vector on cells and $B$ for the block diagonal matrix of column costs $P^z$. Since $MT_i-u_i$ is constant, on the simplex

$$x^TAx=\text{constant}-M(\|R-T\|^2+\|C-D^*\|^2)+2J^Tx-x^TBx.$$

We first describe feasible comparison points. Take any tree on the five rows. Give each of its four edges a distinct column containing both endpoints, and assign three of the remaining columns to each row, respecting the masks. Such placements exist by the positive counts verified below. In units of $1/(19L)$, give each singleton column mass $L$ at its assigned row. The remaining demands are $4(L/5-d_i)$. Orient the tree away from row zero. In reverse order give the child of each edge its remaining demand $x_e$ in that column, and give the parent $L-x_e$, subtracting that amount from its demand. For each tree, `trees` checks that the last demand is zero and $L/6<x_e<5L/6$. This gives a distribution $y$ with both target margins on each such support.

At any local maximum $x$, taking the derivative toward a comparison point $y$ gives

$$M(\|R-T\|^2+\|C-D^*\|^2)\le J^T(x-y)+x^TBy-x^TBx\le 6L.$$

The same estimate holds at a maximum restricted to any one of the described faces, using its own $y$. Hence each margin is within $1/E$ of its target. Each row target is within $1/20000$ of $1/5$. All margins are positive.

In the bipartite graph of positive cells, a cycle permits a two-sided alternating motion preserving both margins. Each cycle column contributes $2P^z_{ij}>0$ to the quadratic coefficient, impossible at a local maximum. In any component with $a$ rows and $b$ columns the masses on both sides agree, so

$$|a/5-b/19|\le 2\cdot24/20000<1/95.$$

The difference is a multiple of $1/95$, so it vanishes. Coprimality forces all rows and columns into one component. The graph is a tree on 24 vertices with 23 edges. At least fifteen columns must be leaves. No row can have four leaf columns since $4(1/19-1/20000)>1/5+2/20000$. Thus every row has exactly three, and the other four columns have degree two. Contracting these four columns gives exactly a tree of the kind just described. The verifier tests all four-edge subsets of the ten row pairs for connectivity, obtaining 125 trees.

### Existence and uniqueness on each face

For any vector $a$ on the 23 edges write $F a$ for its 24 row and column sums. Removing an edge gives a cut. The difference between the sums of the row margins and column margins on one side of the cut equals the edge value up to sign, since internal edges cancel. Hence $\|a\|_1^2\le 23^2\cdot24\|Fa\|^2$ by Cauchy-Schwarz. For a nonzero tangent vector on this face,

$$a^TAa=-M\|Fa\|^2-a^TBa\le(-M+2L\cdot23^2\cdot24)\|Fa\|^2<0.$$

The closed face has a unique maximum by compactness and strict concavity. Apply the cut formula to its difference from $y$. Each edge mass differs from the comparison mass by at most $24/E$. All comparison masses exceed $1/(6\cdot19)$, so this maximum is in the relative interior. Its active payoffs are equal. We still have to test the inactive cells.

### Integer certificates for all payoff comparisons

Write $x$ for the unique face maximum. In comparing two payoffs in one column we may omit the terms $v^Tx-MC_c$ common to both. Scale the remaining payoffs by $19L$ and subtract a common row-zero offset. The exact row terms are

$$W_i=19L\big((u_i-MR_i)-(u_0-MR_0)\big).$$

The score in column $c$ at row $i$ is then $W_i+19LJ_{z,i}-\sum_j P^z_{ij}(19Lx_{jc})$. Use the integer comparison masses to form estimates $w_i$. Begin with $w_0=0$. For a tree edge from $i$ to $j$ of type $z$ with child mass $x_e$ in comparison units, equality of the two active scores gives the rule

$$w_j=w_i+19L(J_{z,i}-J_{z,j})+P^z_{ij}(L-2x_e).$$

The verifier checks this equality of estimated scores and subtracts each inactive score from the active score in the same column, always using the comparison masses. In singleton columns it tests every allowed type and every possible active row.

These are rigorous sign tests. Each scaled mass error is at most $19L\cdot24/E$. Each edge in the row recursion uses two masses, and the path between any two rows has at most four edges. Thus a row difference uses at most eight mass errors. The direct cost terms in a payoff gap use at most three more, one for the active row and two for the inactive row. The total error in any scaled gap is at most

$$11\cdot 2L\cdot19L\cdot24/E<1.$$

All computed gaps are nonzero integers. Every singleton gap is positive. The signs therefore hold at the actual stationary point without rounding or a numerical solve. The pair comparisons use only the row tree and the types of its four pair columns. Singleton placements may change the exact row terms, but the error bound covers every placement.

A negative gap gives an improving inward direction. When all gaps are positive, strict concavity gives strict maximality within the face. For points off the face write the distribution as $(1-t)p+tq$ with $p$ on the face near $x$, $q$ supported outside it and $t>0$ small. The derivative at zero is $2(q^TAp-p^TAp)$, uniformly negative by the strict gaps and continuity. The quadratic coefficient is uniformly bounded, so the payoff is strictly below that at $p$ for sufficiently small $t$. This proves strict local maximality on the simplex.

### Counting the labeled placements

For each row tree the verifier iterates over all choices of a type containing each edge. To assign actual columns, multiply by the number of remaining copies of each chosen type in turn, removing one copy after each choice. This counts distinct injections for the four distinguishable edges. Repeated use beyond the multiplicity gives zero.

For the remaining ordered mask tuple $C$ and quotas $q$ initially all three, remove its last mask $z$ to obtain $C'$. The routine `fill` computes

$$F(C,q)=\sum_{i:\,2^i\text{ set in }z,\ q_i>0} F(C',q-e_i),\qquad F((),q)=[q=0].$$

Each step assigns a specified labeled column. Caching by tuple and quotas preserves labels. The product of this count and the injection count depends only on the multiset of pair types, so `placements` caches it using sorted types. The payoff test uses the original edge order. Each support determines its tree, pair columns and singleton assignment uniquely.

| Result | Tree and type representatives | Labeled supports |
| --- | ---: | ---: |
| All feasible | 5,216 | 15,441,783,200 |
| Some higher inactive payoff | 372 | 846,444,144 |
| All gaps positive | 4,844 | 14,595,339,056 |

The classification excludes every other support, and strict concavity on each face gives at most one ESS there. This proves the exact count for the matrix.

## Geometry for the upper bound

Now $A$ is arbitrary and symmetric. Write $Q(v)=v^TAv$. On the support face of a strict local maximum the first derivative in every tangent direction is zero and $Q$ is negative definite on that tangent space. Otherwise there is a flat or upward curving line. Strict concavity on the face precludes any other local maximum there, even on its boundary. Thus supports are unique and incomparable. For distinct maxima $x,y$ we also have $Q(y-x)>0$, since a quadratic with strict local maxima at both ends of a segment must curve upward.

Use the complements of supports as members of an antichain. A link at $P$ keeps members containing $P$ and removes $P$ from each. The points are still strict maxima on the simplex with the coordinates of $P$ fixed to zero. Taking subfamilies is always allowed. Restricting the available vertices for missing sets does not require any more coordinates to be fixed to zero.

### Ordering and separation

Call a family ordered if the points can be ordered so every nonempty positive combination of forward displacements has positive $Q$. This property passes to subfamilies and links since the same displacements are used. A singleton member makes the family ordered. Indeed, if there is another point, $Q$ on the sum-zero space has a positive direction and is negative definite on the codimension-one subspace tangent to that singleton's facet. Completing the square gives coordinates $Q=s^2-\|u\|^2$. Use a common origin and order by $s$. For every forward difference $s>\|u\|$, a condition preserved by positive combinations. Families of size at most one need no comparison.

Fix an interior point $y$ in the order, with missing set $S$. Every other point $x$ has positive total mass on $S$ by incomparability. Restrict $x-y$ to $S$ and divide by that mass to get a probability vector. The convex hull of the earlier vectors is disjoint from that of the later vectors. Otherwise subtract the earlier convex combination of the full normalized displacements from the later one. The result has positive $Q$ by the order, yet vanishes on $S$ and is tangent at $y$.

Strictly separate the two compact convex hulls, for example by the perpendicular bisector of a shortest segment joining them. Since the vectors have sum one, absorb the threshold into the linear functional. It is positive on earlier vectors and negative on later ones. Partition $S$ into $B,C$ by putting positive coefficients in $B$, negative coefficients in $C$ and assigning zeros arbitrarily. Both parts are nonempty. No earlier member contains $B$ and no later member contains $C$. At the first point take $B$ empty, $C=S$, and at the last take the reverse, using incomparability.

In particular singletons must be endpoints. Every link has at most two singleton members, so linking at one vertex shows the graph of pair members has maximum degree two. An interior pair has one vertex entering, absent from all earlier members, and one leaving, absent from all later members. If there is a singleton, reverse the order if necessary to put it first. The earliest edge of a hypothetical cycle is interior because a singleton precedes it and the rest of the cycle follows it. The other cycle edge at its leaving vertex would then occur later, a contradiction. Thus the pair graph is a forest in that case.

## Counting by weight

Put $N=58$. At depth $p=|P|$ assign each residual member of size $s$ the integer weight

$$W(p,s)=\frac{N!\,s!}{(p+s)!},\qquad 1\le s<N-p.$$

Initially every member has weight $N!$. For $s\ge2$ the identity $sW(p+1,s-1)=W(p,s)$ counts its weight by summing over all its vertex links.

The tables count members of size at least two on $m$ available vertices. For a fixed pair count $e$ we bound their total weight, with reduced charges in one general table at depth 27 as specified below. The ordered table returns all such bounds indexed by $e$, and the general table returns their maximum. Only realizable cases need to be covered. For $m<2$ or $p\ge N-2$ the weight is zero. Otherwise we include $eW(p,2)$ directly. All recursive links increase $p$ and decrease $m$.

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

Descending in $r$, it covers any remaining deficits for sizes $2r$ and $2r+1$ by ceiling division. The check at each step compares the current price times the occurrence count to the remaining deficit. Later increases and smaller-index prices only add coverage. Since each kind of occurrence is used at most once per subset, the total beyond pairs is at most $\sum_r D_rt_r$. The two occurrence types cancel the factor two in the checked inequalities. This pays the full weight of each member even if only one of its vertices entered at an exchange.

### Charging the first and last large members

Call members of size at least three large. The first large member can use the full first-occurrence count for every subset size. The last large member can likewise use the full last-occurrence count. For $r\ge2$ we can simply record occurrences among large members only. The original first and last claims remain valid, and an entire large member occurs only once by incomparability.

For $r=1$ the budget is only $k$, so we need a separate argument. Give each of the $k$ initial vertices its own slot, and let the entering vertex inherit the slot of the leaving vertex at each selected exchange. Use first and last occurrences of slots among large members. A vertex claimed as first by separation cannot have entered at a preceding selected pair, since that pair would already contain it. Thus it is the original occupant of its slot, and this is the first large member using that slot. Reversing the exchanges proves the last claim. At the first large member all its slots are new, even if some have already changed occupants. At the last large member all its slots are used for the last time.

For the first large member of size $s$, this gives at least $U(s,0,r)$ charges for each $r$, including the last occurrence of the whole set when $r=s$. Reverse first and last at the other end. In doubled weight units the surplus at each end is therefore at least

$$E=\min_{3\le s\le L}\left(\sum_r t_r U(s,0,r)-2W(p,s)\right)\ge0.$$

With at least two large members the surplus is at least $2E$, so their total weight is at most $\sum_r D_rt_r-E$. With at most one, use $W(p,3)$ because $W(p,s)$ is nonincreasing in $s$. We refine the multiple-member case below. When $L<3$ the contribution from large members is zero.

### Extra pair occurrences lost at exchanges

There is further slack in $D_2$ when there are at least two large members. Call a first occurrence charged if it is one of the required first occurrences in the calculation above. At the first large member charge every pair as first. At interior large members charge the pairs containing $B$ as first and those containing $C$ as last. At the last large member charge every pair as last. Whole-set charges at the opposite end have size at least three and do not affect this argument.

Consider the list of possible pairs formed initially and newly created at each exchange. These pairs are distinct because each entering vertex is new to the current sets. At least $\lceil h/2\rceil$ of the $D_2$ possible pairs have no charged first occurrence. To see this, account for the $h$ exchanges as follows.

* Before the first large member, each exchange destroys $k-1$ possible pairs containing its leaving vertex. They never occur in a large member. These destroyed groups are disjoint.
* For each subsequent exchange, follow its entering vertex $v$. If $v$ occurs in no large member, take one of the $k-1$ new pairs created at that exchange. These choices are distinct and could not have been destroyed before the first large member.
* Group the remaining exchanges by the first large member using their entering vertex. For a group of $d$ vertices at a member of size $s$, all $d(s-1)-\binom d2$ pairs meeting those vertices occur here for the first time among large members. At an interior member none of these vertices can by itself be $B$, since it already occurred at its exchange. If $|B|=1$, at most $d$ of these pairs are charged, and $d\le s-1$. This leaves at least $d(s-2)-\binom d2\ge d/2$ uncharged. If $|B|\ge2$, at most one pair is charged. This also leaves at least $d/2$ since $s\ge3$ and $d\le s$. At the last large member none is charged as first.

The last groups concern pairs that occur, disjoint from the unused pairs in the first two cases. Different groups count different first occurrences. This proves the claimed saving. Reversing the order saves as many last occurrences. Together the two savings reduce the bound in ordinary weight units by $\lceil h/2\rceil t_2$ with $t_2=0$ when absent. The final bound beyond pairs for $L\ge3$ is

$$\max\left(W(p,3),\ \sum_r D_rt_r-E-\lceil h/2\rceil t_2\right).$$

The routine `occurrences` caches this bound by depth, vertex count and exchange count. The ordered table also applies a vertex bound. At a vertex of pair degree $g$, the link of larger members avoids the $g$ neighbors. The incident pairs supply $g$ singleton witnesses. The order passes down even if $g=0$, so the score is the maximum entry of `ordered(p+1,m-1-g,g)`. Sum these scores by the degree calculation below, using this vertex bound alone at $p<20$ and the smaller of the vertex and occurrence bounds at $p\ge20$. This saves work at shallow depths.

### Retaining forbidden edges across several links

The routine `general(p,f)` bounds the required charges on all $m=N-p$ remaining vertices. Besides the graph $G$ of actual pairs, keep a simple graph $F$ of $f$ forbidden pairs. It has two properties.

1. No current member contains an edge of $F$.
2. The link at either endpoint of each edge of $F$ is ordered.

Initially $F$ is empty. We discard it outside depths 27 through 30, which only weakens the requirements. The graphs are disjoint, so $e=|G|\le\min(m,\binom m2-f)$. For $m=3$ only pairs can contribute. Otherwise, for each vertex $v$ let $g,j$ be its degrees in $G,F$, respectively. To bound the contribution from larger members take their link at $v$.

* If $g>0$, the incident pairs become singleton witnesses. If $g=0$ and $j>0$, the second property of $F$ supplies the order. In both cases the larger members in this link avoid all $g+j$ neighbors by incomparability or the first property. Use the maximum of `ordered(p+1,m-1-g-j,g)` after the adjustment below. No forbidden edges need to be passed to this ordered calculation.
* If $g=j=0$, use `general(p+1,e+f)`, called `free` in the code. All edges of $G\cup F$ survive. The old prohibitions still hold and incomparability forbids every actual pair in a larger member. Each endpoint of an edge of $G$ had an ordered link because that link included a singleton. For an endpoint of an edge of $F$ we already had an ordered link. Linking there and at $v$ commutes, and an order passes to subfamilies and links. This proves the second property for the whole union.

It follows inductively that $F$ at depth $p=27,28,29,30$ is a union of at most $p-26$ graphs of maximum degree two. Thus $j$ ranges from zero to $J=\min(f,\max(0,2(p-26)))$, inclusive, and `width` is $J+1$. Outside these depths $f=0$ after discarding. This argument uses all surviving edges together, even if several earlier graphs met at one vertex.

### Moving weight between links at depths 26 and 27

Only the general recursion uses this change. Its target is the usual total weight at every depth except 27. At depth 27 it charges pairs in full. For each member of size at least three there, decompose its weight into vertex contributions by the link identity. Count a contribution at a vertex with $j>0$ at two thirds of its usual value and all others in full. This defines the quantity bounded by `general(27,f)` for any admissible forbidden graph. The target agrees with ordinary weight when $f=0$. The ordered tables themselves always bound ordinary weight.

At depth 26, $F$ has been discarded. Split vertices into nonisolates and isolates of the actual pair graph $G$. At an isolate $y$ using `free`, the forbidden graph in the child at depth 27 is exactly $G$, since no edge is lost. Thus the discounted vertices in that child are exactly the parent nonisolates. Compensate at depth 26 by charging the link at every nonisolate in full for its pairs and at four thirds for every larger member.

To verify coverage, consider a residual member $S$ of size $s$ at depth 26. Pairs are counted directly. A triple gives only pairs in the vertex links, so all its contributions are unchanged. For $s\ge4$, a discount in the child at $y\in S$ applies to the second link at each nonisolate $x\in S$. For fixed $x$, at most $s-1$ choices of $y$ can incur that discount. Their total reduction is at most

$$\frac{s-1}{3} W(28,s-2)=\frac13 W(27,s-1).$$

This is exactly the extra amount charged at $x$ for $S$. Every reduction has one such $x$. The same argument works if some isolates use a full ordered bound instead of `free`, since this only removes discounts. Consequently the sum bounds the full weight at depth 26. The two thirds rule at depth 27 uses only ordinary child weights at depth 28, so the argument is inductive.

For implementation, put $Z=W(p+1,2)$. Let $X$ be entry $k$ of `ordered(p+1,m-1-g-j,g)`, so $kZ$ accounts for its pairs. The routine `adjusted` returns

$$R_{gj}(k)=
\begin{cases}
X+\lceil (X-kZ)/3\rceil & p=26,\\
\lceil 2X/3\rceil & p=27,\ j>0,\\
X & \text{otherwise}.
\end{cases}$$

These expressions are nondecreasing in $X$ for fixed $k$ and round upward. At depth 26 the code also allows the extra third when using an ordered bound at an isolate, a harmless overestimate. The routine `child_max` takes the maximum over $k$. At depth 27 a direct ordered bound on the whole family is still valid because the reduced total is at most ordinary weight. At depth 26 the same direct bound covers the ordinary target without expanding the links.

### Allocating degrees

Write $B_{gj}$ for the adjusted child maximum when $g+j>0$ and use $B_{00}=\mathrm{free}$. The degree calculation also applies in the ordered recursion with $f=J=0$, using its ordinary ordered child scores throughout.

If $u$ vertices have actual degree two then the numbers of vertices of degrees zero, one and two are $m-2e+u$, $2e-2u$ and $u$. We have $\max(0,2e-m)\le u\le e$. A nonempty forest has at least two leaves, reducing the upper endpoint to $e-1$. The same reduction applies to any simple graph with one or two edges.

For integers $r,d$ with $d>0$ put $H_g=\max_j(dB_{gj}-rj)$ over the allowed range $0\le j\le J$. Since the forbidden degrees sum to $2f$, the weight beyond pairs is bounded by

$$\left\lfloor\frac{(m-2e)H_0+2eH_1+u(H_0-2H_1+H_2)+2fr}{d}\right\rfloor.$$

Take the larger endpoint value in $u$. For $f>0$ the function `allocation` tries the three slopes $(B_{gJ}-B_{g0})/J$ for $r/d$ and takes the smallest bound. When $f=0$, only $j=0$ is possible and no slope is needed. Each choice is valid separately. The ordered table uses $f=0$ and the same degree calculation.

## A sign restriction on triples

The additional bound in `sharp` is used at depths 26 through 30 with $m=N-p$ and $e\ge3$. We work in the current simplex after linking, so a pair or triple means a residual missing set. Call vertices incident to the pair graph $G$ nonisolates. Only the counted members are needed here.

A pair member gives a negative definite tangent space of codimension two in the sum-zero space $V$. Thus $Q$ has at most two positive eigenvalues there. With at most one positive eigenvalue the family is ordered. Indeed, if there are two or more points, diagonalize to $s^2-\|u\|^2$ with possible extra null coordinates and order by $s$ as before. The routine includes the ordered bound for this case.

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

For the actual saturation pattern set $n_l=l$ at saturated prefixes and $n_l=l+1$ elsewhere. Then $D_l\ge n_l$, and every one of those $D_l$ neighbors has value greater than the absolute value of negative number $l$. If $h=P$, the final prefix must saturate since $D_h\le P$. These conditions allow extra patterns, which can only increase the upper bound.

Apply the partner count and forest argument separately at each nonisolate. The resulting caps on nonexceptional triple counts are

$$r_l=m-2-n_l\quad\text{for negative rank }l,\qquad
r'_u=\max(0,c-1+|\{l:n_l<u\}|)\quad\text{for nonnegative rank }u.$$

Indeed the negative has at most $m-1-n_l$ partners. The nonnegative has at most $c+|\{l:n_l<u\}|$.

### Pricing the individual limits with and without leaves

Use $r_v$ for each nonisolate's cap on nonexceptional triples and $k_v$ for the total number of triples through it. Let $D$ be the number of isolates with positive diagonal. The exceptional triples imply

$$\sum_{v\text{ nonisolated}}\max(0,k_v-r_v)\le 3a+4D.$$

Indeed each leaf can account for one exceptional triple contributing at most three incidences. Each positive-diagonal isolate accounts for at most two, each with at most two nonisolated vertices. Degree-two vertices cannot have exceptional triples at their own endpoints.

Put $Z=W(p+1,2)$. Choose $t=Z$ when $a=0$ and $t=\lfloor 3Z/4\rfloor$ otherwise. For $f=0$ use $w=0$. Otherwise try $w=\lfloor iZ/20\rfloor$ for $i=75,80,85,90,95,100,105,110$ at depth 27 and $i=10,11,12,13,14,15$ elsewhere. Any one choice works independently.

For $g=1,2$ and $0\le j\le J$, use the adjusted entry $R_{gj}(k)$ defined above. Its index counts child pairs, exactly the triples at that vertex. The routine `ranked` computes

$$V_g(r)=\max_{j,k}\big(R_{gj}(k)+wj-t\max(0,k-r)\big)$$

over available indices. It first takes the maximum of $R_{gj}(k)+wj$ over $j$ at fixed $k$, then takes prefix maxima through $r$ to handle $k\le r$. A backward sweep takes the larger of the current prefix bound and $V_g(r+1)-t$. This covers every $k>r$ with its exact penalty, while the prefix already covers smaller indices.

With no leaves, `cycle_charge` maximizes $\sum_v V_2(r_v)$ by a short recurrence for each $h$. First use the formal baseline $n_l=l+1$ at every rank, even where the last rank must saturate. The negative cap is then $m-3-l$ and the nonnegative cap at rank $u$ is $\max(0,c-1+\min(h,\max(0,u-2)))$. A saturation at $l$ raises the negative cap by one. It changes the count $|\{l:n_l<u\}|$ only for $u=l+1$, if that rank exists, giving new cap $\max(0,c-1+l)$. Thus the two changes in $V_2$ give an additive gain $g_l$, with no overlap between different indices.

Let $A_l$ be the best total gain through rank $l$, starting with $A_{-1}=A_0=0$. Skipping $l$ gives $A_{l-1}$, while taking it gives $A_{l-2}+g_l$ because consecutive saturations are forbidden. Exclude the second option at $1$ and $P-1$ and the first option at $l=P$. The variables `prev,curr` store consecutive optima. Maximizing the baseline plus the final gain over $h$ covers all cycle cases.

With leaves, use the two lists from `leaf_caps` for each feasible $h,d$. For a list with $l$ leaves, start with the sum of $V_2$ and add the $l$ largest differences $V_1(r)-V_2(r)$ in the list, even when some are negative. Indeed these are the best possible changes when assigning $l$ ranks to leaves. Use $l=d$ on the negatives and $l=a-d$ on the nonnegatives. This permits every actual assignment. Maximize the combined sum over $h,d$. Call the resulting nonisolate bound $H$.

An isolate with $j>0$ has an ordered link by inheritance. An isolate with positive diagonal also has an ordered link, even when $j=0$. For these use the adjusted ordered score plus $4t$ to cover possible exceptions. All other isolates have $j=0$ and can use the recursive score `free`. Thus a common isolate bound is

$$I=\max\left(\mathrm{free},\max_{0\le j\le J}\left(4t+wj+\max_k R_{0j}(k)\right)\right).$$

On summing, the forbidden degrees contributed $2fw$. The subtractions at nonisolates are at most $t(3a+4D)$, and the $D$ positive-diagonal isolates already supplied $4tD$. Hence the bound beyond pairs is

$$H+3at+cI-2fw.$$

For each degree count take the minimum of the price bounds from `charge_at` and the coarse bound below. The code may stop trying prices once the value including pairs is at most the running maximum, since further minimization cannot change that maximum. Add the pair weight, maximize over degree counts and include the ordered case with at most one positive eigenvalue. The initial running maximum in `sharp` includes the best bound already obtained for earlier pair counts in `general`. Including this value cannot change the final maximum. The routine `sharp` can skip a degree count if the sum of pair weight and $a\max_j B_{1j}+b\max_j B_{2j}+c\max_j B_{0j}$ is already covered by its running maximum. This coarse bound allows every vertex its best forbidden degree independently.

Finally `general` takes the smaller of the original degree bound and this refinement for each eligible pair count, then the maximum over pair counts. It skips the refinement when the original bound is already covered by an earlier count. All calls to child links increase depth, and the same-depth ordered case uses only the separate ordered recursion.

## Root calculation

A full-support maximum is unique by strict concavity. Otherwise remove the $b$ singleton members and their vertices. Incomparability ensures that the remaining members avoid those vertices. For $b=0$ use `general(0)`. For $b=1,2$ use the maximum entry of `ordered(0,58-b,b)` with the singleton witnesses retained in the order. Divide by $58!$, round down and add $b$.

| Singletons | Bound including singletons |
| --- | ---: |
| 0 | 3,354,536,758,130,122 |
| 1 | 329,012,470,884,826 |
| 2 | 211,149,055,895,052 |

Before rounding the zero-singleton value is $1{,}958{,}871{,}676{,}299{,}810{,}900{,}421/583{,}947$. The proof uses strict negative curvature on the active face, nonpositive inward derivatives and positivity along displacements between distinct maxima. Inactive payoff ties are allowed throughout.

## Credits

The upper proof and verifier adapt the order-54 certificate [#993](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/993), including its exchange of weights between successive depths. Here the exchange is at depths 26 and 27, with the sign refinement through depth 30. The lower proof uses the same five-row framework with new column types, cell bonuses, and an integer enclosure for the face payoff gaps.

The order-54 certificate adapts the order-52 proof and verifier [#987](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/987), including the five-row integer game, the count by column masks and the recurrence for saturated prefixes. Neighboring orders 55 and 56 appear in [#994](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/994) and [#995](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/995). The order-52 work builds on the order-50 construction and verifier [#986](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/986) and the parallel order-51 calculation [#988](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/988). The adjacent order-53 certificate is [#990](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/990). We also credit the earlier `max-number-of-ess` submissions.

The order-50 work in turn adapts the order-48 certificate [#983](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/983), moving both depth ranges up by one and caching the exchange bounds. Its complete-grid representative checks are the starting point for the lower proof. The neighboring order-49 certificate [#985](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/985) also uses five rows and payoff adjustments. Earlier finite certificates include order 47 [#982](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/982) and order 46 [#981](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/981).

The grid construction follows [jaykobdetar #53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53). The margin estimate, tree classification, face checks and ordered exchange use [#957](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/957). The separation, subset prices and joint degree method build on [#958](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/958) and [#960](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/960). The incomplete grids use [#962](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/962) and [#964](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/964). The sign restriction comes from [#963](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/963), the first and last large member calculation from [#967](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/967) and the degree split from [#968](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/968).

The proof and verifier adapt the order 38 certificate [#970](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/970), the row reward and exchange savings of [#969](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/969), and the cycle profiles of [#972](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/972). The order-40 proof and verifier [#973](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/973) are a basis of the upper bound, including inherited orders, accumulated forbidden edges and leaf assignments by rank. Order 41 is treated in [#974](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/974). The order-42 certificate is [#975](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/975). The order-44 proof and verifier appear in [#978](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/978). Neighboring orders 43 and 45 appear in [#977](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/977) and [#980](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/980).

The proof builds on the grid and joint degree work in [#954](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/954) and [#953](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/953), the singleton forest argument in [#919](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/919), and the earlier link bounds in [#914](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/914). The finite series includes #879 for geometric exclusions, #881 for forbidden pairs, #883 for surviving edges, #888 for degree allocation and refinements in #889, #891, #893, #896, #899, #903, #905, #907, #909 and #911. Other finite constructions include #183, #272, #684 and #932. Related growth work includes #350, #380, #420, #445, #462, #483, #572, #592, #605, #613, #627, #637, #693, #736 and [#952](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/952).

## Replay and cross-checks

Run `python -I run.py` with Python 3.12. The verifier uses only standard library modules and integer arithmetic. It reads no data files. Its output matches `claim.json`.

```json
{"interval": ["14595339056", "3354536758130122"]}
```

A separate lower count generated trees from length-three Prüfer words and propagated the row scores from the last remaining edge. It counted singleton placements by inclusion-exclusion on fifteen labeled row slots, dividing by $(3!)^5$. This reproduced the 4,844 accepted patterns and both the candidate and accepted totals.

A second upper calculation enumerated the allowed cycle saturation patterns, maximized directly over the forbidden degree and pair count at each rank, and removed the running maximum over earlier pair counts from the sign refinement. It reproduced the unrounded zero-singleton value and all three root bounds.

The offline replay on `lts-biology-run:ba0c7bb96b07` with one CPU, a read-only filesystem and only `run.py` mounted took 10.36 seconds including Docker startup. Its 50 stdout bytes matched `claim.json`. A separate timed run under the same limits with Python 3.12.16 measured 4.05 CPU seconds and 34,252 KiB peak process RSS through both bounds. Through the lower calculation it measured 0.56 CPU seconds and 20,288 KiB peak RSS. Both `-O` and `-OO` exited with status 1 and empty stdout.
