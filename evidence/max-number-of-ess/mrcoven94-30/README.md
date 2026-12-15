# Bounds for 28 strategies

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess), let $U_{28}$ be the largest number of strict local maxima of $x^T A x$ on the probability simplex, over symmetric rational matrices of order 28. We obtain

$$80{,}640 \le U_{28} \le 10{,}214{,}257.$$

The upper bound is 74.54 percent below the Sperner bound of 40,116,600 and allows ties at inactive coordinates. The main improvement to the forest argument is that in an ordered family, each interior missing pair exchanges one vertex for another. This restricts all larger missing sets at once. The verifier also uses a joint degree bound and a divisibility constraint on seventeen vertices.

The lower count matches jaykobdetar's [#53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53). That submission already certifies 80,640 supports on 28 strategies and reports a construction growth rate. Here we prove exhaustion for a different choice of integer coefficients on the same grid. The verifier checks $80640^{24}>15120^{28}$. The unrestricted maximum remains open and we claim no improvement to the growth rate.

## An integer matrix with exactly 80,640 maxima

Use all cells $(r,c)$ of a four by seven rectangle with index $4c+r$, starting at zero. With $M=10^6$ the matrix is

$$A_{(r,c),(s,d)}=[(r,c)=(s,d)]-M([r=s]+[c=d]),$$

where brackets denote indicators. For cell masses $x$ with row totals $R$ and column totals $C$, the objective is $\|x\|^2-M(\|R\|^2+\|C\|^2)$.

### Exhaustion of the possible supports

At a local maximum the feasible derivative toward the uniform vector $y$ is nonpositive. Expanding $(y-x)^TAx\le0$ gives

$$M\left(\sum_r(R_r-1/4)^2+\sum_c(C_c-1/7)^2\right)
\le \|x\|^2-x^Ty\le1.$$

Each margin differs from its uniform value by at most $1/1000$. Draw the active cells as edges of a bipartite graph on rows and columns. Every vertex occurs. A connected component with $a$ rows and $b$ columns has equal total mass on its two sides, so $|a/4-b/7|\le11/1000<1/28$. Hence $7a=4b$, forcing the whole graph to be connected. A cycle would allow a nonzero alternating displacement $u$ along it, feasible in both directions for small steps, preserving every margin. Its positive curvature $u^TAu=\|u\|^2$ is impossible at a maximum. The graph is a tree with ten edges.

Only three edges exceed the minimum of one per column. At least four columns are therefore singletons. Two such columns at the same row would need $2(1/7-1/1000)>1/4+1/1000$ mass there. Thus each row has exactly one singleton column, and the three other columns have degree two. Contracting those three columns after removing the singleton leaves gives a tree on four rows.

The program encodes each column by its four row bits. It chooses three distinct row pairs covering all rows, which is equivalent to a tree since a triangle would miss a row. The four singletons and three pairs are distinct. This gives $\binom63-4=16$ representatives and $16\cdot7!=80{,}640$ different masks. The program expands every permutation and checks size and uniqueness. It verifies that the six adjacent column exchanges preserve every matrix entry. These generate all column permutations, so a face test for each representative certifies every mask in its orbit by permuting the vector, payoffs and tangent directions.

### Exact face test

For support $S$, fix $b\in S$ and let $E$ have columns $e_i-e_b$ for the other active indices. Writing $x=e_b+Eu$, stationarity on the face is equivalent to

$$Hu=E^TAe_b,\qquad H=-E^TAE.$$

Bareiss elimination on the augmented matrix uses the leading determinants as pivots. Indeed the entries at each stage are minors bordering the preceding leading block, by the two-row, two-column determinant identity. The next entry is the pivot times the old entry minus the product of the two cross entries, divided by the preceding pivot, initially one. Symmetry suffices to update the upper triangle and right side. Every division is checked. Positive pivots prove positive definiteness by Sylvester's criterion and give a unique stationary solution.

Back substitution with $D=\det H$ recovers $z=Dx$ in integers. The verifier checks sum $D$, strict positivity exactly on $S$, zero elsewhere, equal active entries of $Az$ and strictly smaller inactive entries. This proves a strict maximum on the simplex. On the face, strict concavity suffices. For a nearby point with outside mass $t>0$, write it as $(1-t)p+tq$ with $p$ on the face and $q$ supported outside. The derivative at zero is $2(q^TAp-p^TAp)$, uniformly negative for $p$ near $x$ by the strict gaps. The quadratic coefficient is uniformly bounded. Small positive $t$ therefore lowers the objective relative to $p$. Together with exhaustion and uniqueness this proves the exact count for this matrix.

## Geometry for the universal upper bound

Let $Q(v)=v^TAv$ for an arbitrary real symmetric payoff matrix. On the tangent space of the support face of any strict local maximum, $Q$ is negative definite. A stationary line with nonnegative curvature would contradict strictness. Strict concavity there precludes any other local maximum on the closed face. Hence supports are unique and form an antichain. For distinct maxima $x,y$ we have $Q(y-x)>0$, since the quadratic on their segment has strict local maxima at both ends.

Work with the complements of the supports, called members. A link at $P$ keeps members containing $P$ and removes $P$ from each. The same points are still strict maxima on the simplex where $P$ is fixed to zero. We may always take subfamilies. A vertex dropped from the list of available missing coordinates need not be removed from the simplex. In particular, the support face test still uses all coordinates outside the missing set and $P$.

### Ordered families and singletons

Suppose a link contains a singleton member and another member. On its sum-zero space, $Q$ is negative definite on the codimension-one subspace tangent to the singleton's facet. It has a positive direction by the segment test. Completing the square gives coordinates

$$Q=s^2-\|u\|^2.$$

Choose a common origin and order the points by $s$. Every forward displacement has $s>\|u\|$, since differences have positive $Q$. The triangle inequality shows that any nonempty positive combination of forward displacements has positive $Q$ too. We call a family ordered when it carries an order with this combination property. It passes to any subfamily and any further link by keeping the order and the same displacements. Families with at most one point satisfy it vacuously.

A singleton must be an endpoint in such an order. At its point $y$, all other points are positive in the missing coordinate by incomparability. If there were earlier and later points, scale the displacements from $y$ toward them to agree there. Later minus earlier, with these positive scalings, is a sum of forward displacements tangent to the face of $y$, a contradiction. Thus every link has at most two singleton members. In particular the graph of pair members has maximum degree two by linking at a vertex.

### Interior pairs exchange vertices

In an ordered family consider an interior point $y$ missing precisely $i,j$ in the current link. Every other point $x$ has $x_i+x_j>0$. Normalize its displacement from $y$ by this sum, so the two entries become $(a,1-a)$ with $a\in[0,1]$.

The intervals spanned by the earlier and later values of $a$ are disjoint. Otherwise take convex combinations on the two sides giving the same normalized pair of entries. Subtract the earlier combination of normalized displacements from the later one. This is a positive combination of forward displacements after omitting zero coefficients, yet it vanishes on both missing coordinates and is tangent at $y$.

Consequently, after possibly exchanging the names $i,j$, all earlier values are strictly greater than all later ones. Every earlier point is positive at $i$, and every later point is positive at $j$. In the missing sets, $i$ can first occur at this pair and $j$ can last occur here. Call $i$ entering and $j$ leaving.

If a singleton is present, the pair graph is a forest. Reverse the order if necessary so a singleton comes first. The earliest edge on a hypothetical cycle is interior. A later neighboring edge contains its leaving vertex, which is impossible. This proves the forest restriction of #919.

### Counting larger members by the exchanges

Suppose there are $m$ available vertices, $e$ pair members and $b\in\{0,1,2\}$ singleton witnesses outside those vertices. The witnesses are retained in the order but have no weight in this calculation. Since each occupies an endpoint, we can select

$$h=\max(0,e+b-2)$$

interior pairs. In particular we allow an exceptional last pair with one witness, and two exceptional pairs with none.

Process the selected pairs in order. No vertex enters twice or leaves twice, since an entering vertex was absent from every earlier member and a leaving vertex is absent from every later member. If a vertex does both it enters first. Start with the $k=m-h$ vertices that never enter at a selected pair. At each exchange remove the leaving vertex and insert the entering vertex. The removed vertex is present and the inserted one was absent. Every larger member is contained in the current set at its position, since it cannot use a future entering vertex or a past leaving vertex.

Group all members of size at least three contained in the initial set together. For any remaining member take the last selected entrance of one of its vertices. It is contained in the set just after that exchange, since its vertices have already entered or were initially present, and none can have left yet. All members charged to this exchange contain its entering vertex. Linking there leaves sizes at least two on at most $k-1$ vertices. The exchange pair supplies a singleton witness, its leaving vertex, outside this set. This proves the grouping bound used below even if some groups are empty.

## Integer upper-bound calculation

Let $N=28$. If a full-support maximum occurs it is the only one. Otherwise the root members are nonempty proper sets. With $p$ fixed missing vertices, give a residual member of size $s$ weight

$$W(p,s)=\frac{N!\,s!}{(p+s)!}.$$

These are integers, initially $N!$ per member. Since $W(p,s)=sW(p+1,s-1)$ for $s\ge2$, summing contributions over all vertex links of a member gives its exact weight.

Both tables bound families with residual sizes at least two on $m$ available vertices. Entry $e$ bounds the total weight when there are exactly $e$ pair members. Impossible states can be overestimated. For $m<2$ or $p\ge N-2$ no counted member is possible. Otherwise include $eW(p,2)$ directly and bound only the weight of larger members by recursion. Each recursive step reduces $m$.

### Degrees and the ordered table

If $t$ vertices have degree two in the pair graph, the counts of vertices of degrees zero, one and two are

$$(m-2e+t,\ 2e-2t,\ t),\qquad \max(0,2e-m)\le t\le e.$$

For a nonempty forest or for one or two edges there are at least two leaves, reducing the upper endpoint to $e-1$. Given scores $z_j$ for vertices of degree $j$, the function `allocate` maximizes the dot product of the counts and scores at the two endpoints, since it is affine in $t$.

Write $O(w,m,b)$ for `count`, where $w=(w_2,w_3,\ldots)$ lists the current weights by residual size. Only sizes listed are allowed. The wrapper `ordered` initializes $w_s=W(p,s)$ up to $\min(m,N-1-p)$. An empty vector allows no members. We always truncate weights to the available vertex count. In the ordered family the pair graph has at most $m$ edges and at most $m-1$ with a singleton witness. Entry $e$ includes $e w_2$.

Link the larger members at a vertex of degree $j$. They avoid all its neighbors by incomparability. The $j$ incident pairs supply singleton witnesses in this link. The order is inherited even when $j=0$. Sum over all vertices, using child weights $v_{s-1}=w_s/s$ for $s\ge3$. Each member appears $s$ times, so the weight is exact. These divisions are integral because on any descent the divisors are distinct decreasing sizes no greater than $N$, starting from weight $N!$ at the root. The program also checks every remainder.

For the degree calculation take $z_j=\max L_j$, where $L_j=O(v,m-1-j,j)$. The code clips negative available counts to zero for unused degree types. For $m\le16$ we also use the following two refinements. Skipping them elsewhere only relaxes the bounds.

**Exchange groups.** When $h>0$, the grouping argument gives a second upper bound on the weight beyond pairs,

$$O(w,k,b)[0]+h\max O(w',k-1,1),\qquad w'_{s-1}=w_s\quad(s\ge3).$$

The first group has no pairs. Every other member is assigned to exactly one exchange. Its size falls by one when we link at the entering vertex, and its weight stays unchanged. In the program the slice `w[1:k - 1]` contains $w_3,\ldots,w_k$ without division.

**Triple incidences.** A vertex has two distinguished occurrences in an ordered list, its first and its last, possibly at the same member. There are at most $2m$ such occurrences counting the two roles separately. Each pair uses at least two, by the exchange argument for interior points and directly at an endpoint. Each triple uses at least one, as follows.

For an interior triple $S$ at $y$, restrict every displacement $x-y$ to $S$ and divide by the sum on $S$, positive by incomparability. These normalized triples are probability vectors. The convex hulls for earlier and later points are disjoint by the same tangent contradiction as for pairs. A linear functional strictly separates them at threshold zero. Indeed, the direction between closest points separates the two compact convex sets at the midpoint projection, and a constant shift of its coefficients absorbs that threshold because entries sum to one. The coefficients have both signs. One sign occurs only once among the three coordinates. All vectors on the corresponding side must be positive at this coordinate, so no member on that side contains it. Thus the triple is its first or last occurrence. An endpoint triple satisfies this directly.

Consequently the number of triples is at most $2m-2e$. Index $t$ of a child row counts triples through that vertex, so the sum of all indices is at most $6(m-e)$. For any nonnegative integer price $a$, use

$$z_j=\max_t(L_j[t]-at)$$

in the degree calculation and add $6a(m-e)$. This pays back at least the total deducted. The verifier takes the minimum over the unpriced bound and prices $\lfloor i v_2/6\rfloor$ for $1\le i\le6$ when triples are allowed.

### General table and the forbidden graph

The row $G(p,m,f)$ in `general` does not assume an order. An optional forbidden graph of $f$ edges and maximum degree two may be given. No counted member may contain a forbidden edge. Thus actual pairs are disjoint from these edges and $e\le\min(m,\binom m2-f)$. Their weight is $eW(p,2)$.

With $f=0$ use the degree calculation. At an isolated vertex the score is $\max G(p+1,m-1,0)$. For $(p,m)=(12,16)$ and $e<m$, retain the $e$ actual pairs as forbidden edges in this isolated vertex's link, using $\max G(p+1,m-1,e)$ instead. They all survive and incomparability forbids them. For positive degree $j$, there are $j$ singleton witnesses after linking, so we have an order and use the maximum of `ordered(p+1,m-1-j,j)`. In every case the sum over links uses the weight identity for $W$.

When $f>0$, `split` treats both degrees. For actual degree $j$ and forbidden degree $q$, set $r=m-1-j-q$, excluding both sets of neighbors. Write $B_j(q)$ for the maximum of $G(p+1,r,0)$ if $j=0$, and of `ordered(p+1,r,j)` otherwise. We may forget any further forbidden edges. For any integer $a$ take

$$z_j=\max_{0\le q\le\min(f,2,m-1-j)}(B_j(q)-aq).$$

Add $2fa$ to the degree calculation since the forbidden degrees sum to $2f$. Each choice is valid even for a negative price. The program tries zero and the rounded-down slopes between pairs of entries in each $B_j$ row. It needs no optimality assumption.

### Seventeen available vertices

At $(p,m,e,f)=(11,17,0,0)$ put $R=G(12,16,0)$ and let $t_i$ count triples through vertex $i$. Their total incidence is divisible by three. The deficit $D=\sum_i(16-t_i)$ is nonnegative and congruent to $272\equiv2\pmod3$. For vertices $i,j$ at most two triples contain both by the singleton bound in their link. The shortfalls from two on pairs incident with $i$ sum to $2(16-t_i)$. Each shortfall is shared with another vertex, so $16-t_i\le D/2$.

If $D=2$, exactly two vertices have deficit one and all others have deficit zero. This yields $T=15R[16]+2R[15]$. Otherwise $D\ge5$. The function `triples` checks entry by entry that $16R[t]\le tR[16]+(16-t)R[0]$ and $R[16]\ge R[0]$. Summing gives at most

$$17R[16]-5(R[16]-R[0])/16\le T,$$

where the last inequality is checked by integer multiplication.

### Root

Remove the singleton members and their vertices, retaining the singletons as witnesses. With none use the general table. With one or two use the ordered table. Maximize over pair counts, divide by $28!$, round down and add the singleton count. Including the separate full-support case of at most one gives the stated bound.

| Singleton complements | Upper bound including them |
| ---: | ---: |
| 0 | 10,214,257 |
| 1 | 5,037,650 |
| 2 | 2,457,762 |

## Credits and scope

The grid and tree supports come from [jaykobdetar #53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53). The large margin penalty, Bareiss test and degree calculations adapt the companion order 26 certificate. The order 27 companion also uses joint degree bounds. The immediate PR references for the method are [#919 (mrcoven94-26)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/919) for the singleton forest lemma and [#914 (mrcoven94-25)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/914) for the preceding link bounds. These identifiers credit earlier submissions only.

The finite series includes [#879](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/879) for geometric exclusions and exact checking, [#881](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/881) for the forbidden graph, [#883](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/883) for surviving edges and [#888](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/888) for degree allocation. Further refinements appear in #889, #891, #893, #896, #899, #903, #905, #907, #909 and #911 in the same repository. Other finite constructions include mprocto8 #183, green87945 #272, darbybailey #684 and Tister #932. The benchmark of 15,120 at order 24 is from [Bomze, Schachinger and Ullrich, Table 1](https://optimization-online.org/wp-content/uploads/2016/05/5452.pdf). Related growth work includes #350, #380, #420, #445, #462, #483, #572, #592, #605, #613, #627, #637, #693, #736 and #952.

On 15 December 2026 the [open PR search](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls?q=is%3Apr+is%3Aopen+max-number-of-ess) returned 36 matches through #952. Their claims and evidence headings and the local evidence directory showed no other interval for the finite optimum at order 28. This comparison includes pending work. In particular #53 already addresses this dimension for the lower construction.

## Replay and checks

Run `python -I run.py` with Python 3.12. The program is self-contained and uses only integer arithmetic. Its sole stdout line is `{"interval": ["80640", "10214257"]}` (36 bytes including newline).

With only `run.py` mounted read-only in the offline one-CPU image `lts-biology-run:ba0c7bb96b07`, two replays took 2.82 and 2.35 seconds including startup. A separate measured replay used less than 1.48 CPU seconds, 20,908 KiB peak process RSS and 21,823,488 bytes peak cgroup memory. Both `-O` and `-OO` exited with status 1 and empty stdout.

For additional checks I ran the face test individually on all 80,640 masks. A separate rational elimination on the 16 representatives solved $(5M J-A_{SS})u=\mathbf1$ with $J$ all ones and normalized $u$ to unit sum. Both the minimum active mass and minimum inactive payoff gap exceeded $3571/100000$. I also recomputed the upper bounds by reconstructing weights from the sizes at which payments were divided, enumerating degree counts and forbidden incidence totals, and tracking both total and maximum deficit on seventeen vertices. All three root bounds agreed.
