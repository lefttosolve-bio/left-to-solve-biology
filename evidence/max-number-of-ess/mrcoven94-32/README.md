# Bounds for 31 strategies

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess), let $U_{31}$ denote the largest number of strict local maxima of $x^TAx$ on the probability simplex over rational symmetric matrices of order 31. We prove

$$241{,}920 \le U_{31} \le 66{,}295{,}631.$$

An integer matrix attains the lower endpoint exactly. The upper endpoint is 77.94 percent below the Sperner bound $\binom{31}{15}=300{,}540{,}195$. The upper proof applies to every real symmetric matrix, including games with ties at inactive coordinates. The exact optimum remains open. The contribution is a finite interval at order 31. The lower endpoint uses the product of known constructions and gives no improvement to the asymptotic growth rate.

## An explicit matrix with exactly 241,920 ESSs

Use zero-based indices. Strategies $0$ through $27$ are cells $(r,c)$ in a four by seven grid with index $4c+r$. Strategies $28,29,30$ form a second block. Write $M=10^6$. The entries within the grid are

$$A_{(r,c),(s,d)}=[(r,c)=(s,d)]-M([r=s]+[c=d]),$$

where brackets are indicators. The second block is $I_3-MJ_3$, where $J_3$ is all ones. All entries between blocks are zero.

### Why the supports are exhaustive

For a unit mass distribution $x$ on the grid with row totals $R$ and column totals $C$, write

$$G(x)=\|x\|^2-M(\|R\|^2+\|C\|^2).$$

If the grid has mass $t$ and the second block has normalized distribution $z$, the full objective is

$$t^2G(x)+(1-t)^2(\|z\|^2-M).$$

Both coefficients are strictly negative since $\|R\|^2\ge 1/4$, $\|C\|^2\ge1/7$ and each squared distribution norm is at most one. Thus neither endpoint of the mass interval is locally maximal. For fixed normalized distributions the objective is strictly concave in $t$, with a unique interior maximum. At any local maximum the normalized distributions must separately be local maxima. In the second block this forces a pure strategy, since transferring mass between two positive entries gives positive curvature.

At a grid maximum take the feasible derivative toward the uniform distribution $y$ on the grid. Expanding the nonpositive derivative and dividing by two gives

$$M\left(\sum_r(R_r-1/4)^2+\sum_c(C_c-1/7)^2\right)
\le \|x\|^2-y^Tx\le1.$$

Every margin is within $1/1000$ of its uniform target. Form the bipartite graph of active cells on rows and columns. Every vertex is used. In a component with $a$ rows and $b$ columns, the masses on the two sides agree. Thus $|a/4-b/7|\le 11/1000<1/28$, forcing $7a=4b$. Only the full graph can be a component. A cycle would admit an alternating displacement along its edges in either direction, preserving all margins and having positive curvature. Hence the graph is a tree with ten edges.

At least four columns have degree one. Two such columns on one row would require $2(1/7-1/1000)>1/4+1/1000$ mass. Each row therefore has exactly one singleton column, and each other column has degree two. Delete the singleton leaves and contract the three two-cell columns to obtain a tree on the four rows.

The verifier chooses three distinct row pairs covering all four rows. Such a graph is a tree because a triangle would miss a row. There are $\binom63-4=16$ possibilities. Represent each column by four row bits. All seven masks are distinct, giving $7!$ labelings for each tree. The three choices in the second block yield

$$16\cdot7!\cdot3=241{,}920$$

supports of size eleven. The verifier generates every mask and checks uniqueness. It checks that the six adjacent column transpositions and the two adjacent exchanges in the second block preserve all entries of the full matrix. These generate all labelings, so they transport each representative's stationary vector, payoff comparisons and tangent quadratic form to every support in its orbit.

### Exact face verification

For each of the 16 representative supports $S$ of the full matrix $A$, choose the last active index $b$ and let $E$ have columns $e_i-e_b$ for the other active indices. A stationary point $x=e_b+Eu$ satisfies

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

In particular singletons must be endpoints. Every link has at most two singleton members, so linking at one vertex shows the graph of pair members has maximum degree two. An interior pair has one vertex entering, absent from all earlier members, and one leaving, absent from all later members. If there is a singleton, reverse the order if necessary to put it first. The earliest edge of a hypothetical cycle is interior because a singleton precedes it and the rest of the cycle follows it. The other cycle edge at its leaving vertex would then occur later, a contradiction. Thus the pair graph is a forest in that case.

## Counting by weight

Put $N=31$. At depth $p=|P|$ assign each residual member of size $s$ the integer weight

$$W(p,s)=\frac{N!\,s!}{(p+s)!},\qquad 1\le s<N-p.$$

Initially every member has weight $N!$. For $s\ge2$ the identity $sW(p+1,s-1)=W(p,s)$ counts its weight by summing over all its vertex links.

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

The table `general(p,m,f)` requires no order. A graph $F$ of $f$ forbidden edges has maximum degree two. No member contains such an edge. Forgetting edges only enlarges the class being bounded. The verifier discards $F$ outside depths 13 and 14. The actual pairs form a graph $G$ disjoint from $F$, so $e\le\min(m,\binom m2-f)$. If $m<3$, or $m=3$ with any edge of either graph, or $p=N-3$, no larger member is possible.

For a vertex with degrees $g$ in $G$ and $j$ in $F$, take the link of the larger members. Delete its neighbors in both graphs from the available list, leaving $m-1-g-j$ vertices. For $g>0$ use the ordered table with $g$ witnesses. For $g=0$ at least $e-2j$ edges of $G$ and $f-2j$ edges of $F$ survive, since every removed edge meets one of the $j$ neighbors. Surviving actual pairs are forbidden by incomparability. Use the general table retaining $\max(0,e-2j,f-2j)$ forbidden edges from the better graph. Maximize each child table over its pair count to get the score $B_{gj}$.

If $u$ vertices have actual degree two then the numbers of vertices of degrees zero, one and two are $m-2e+u$, $2e-2u$ and $u$. We have $\max(0,2e-m)\le u\le e$. A nonempty forest has at least two leaves, reducing the upper endpoint to $e-1$. The same reduction applies to any simple graph with one or two edges.

For integers $r,d$ with $d>0$ put $H_g=\max_j(dB_{gj}-rj)$ over the allowed range $0\le j\le\min(f,2,m-1-g)$. Since the forbidden degrees sum to $2f$, the weight beyond pairs is bounded by

$$\left\lfloor\frac{(m-2e)H_0+2eH_1+u(H_0-2H_1+H_2)+2fr}{d}\right\rfloor.$$

Take the larger endpoint value in $u$. The function `allocation` tries zero and every chord slope within each score row for $r/d$ and takes the smallest bound. Each choice is valid separately. The ordered table uses $f=0$ and the same degree calculation.

### Root calculation

A maximum of full support is the only maximum by strict concavity. Otherwise remove $b$ singleton members and their vertices. Incomparability ensures that the remaining members avoid those vertices. Use `general` at $b=0$ and `ordered` with the retained witnesses at $b=1,2$. Maximize over pair counts, divide by $31!$, round down and add $b$.

| Singletons | Bound including singletons |
| --- | ---: |
| 0 | 66,295,631 |
| 1 | 9,397,134 |
| 2 | 5,568,515 |

Before rounding, the largest table entry with zero singletons divided by $31!$ is exactly $15\binom{31}{15}/68$. The verifier checks this identity by cross multiplication.

These cases exhaust the possibilities. The universal proof used negative curvature on active faces and positivity along segments between distinct maxima. It never assumed strict gaps at inactive coordinates.

## Relation to earlier work

The lower construction combines the grid of [jaykobdetar #53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53) with a three-choice block. The margin estimate, support classification, exact face check and ordered pair exchange come from the [order 28 certificate #957](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/957). The ordered table, separation into two parts, subset prices and joint degree routine adapt the [order 29 certificate #958](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/958). At order 31 these calculations suffice without the special seventeen-vertex cases used there.

The proof builds on the grid and joint degree work in [#954](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/954) and [#953](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/953), the singleton forest argument in [#919](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/919), and the earlier link bounds in [#914](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/914). The finite series includes #879 for geometric exclusions, #881 for forbidden pairs, #883 for surviving edges, #888 for degree allocation and refinements in #889, #891, #893, #896, #899, #903, #905, #907, #909 and #911. Other finite constructions include #183, #272, #684 and #932. Related growth work includes #350, #380, #420, #445, #462, #483, #572, #592, #605, #613, #627, #637, #693, #736 and [#952](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/952).

On 15 December 2026 the [open PR search](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls?q=is%3Apr+is%3Aopen+max-number-of-ess) returned 40 matches through #958. I found no other finite order 31 claim in their evidence or the local evidence directory.

## Replay and error checks

Run `python -I run.py` with Python 3.12. The verifier reads no external files and uses only standard library integer arithmetic. Its only stdout line matches `claim.json` byte for byte, including the newline.

```json
{"interval": ["241920", "66295631"]}
```

Two offline runs with one CPU, a read-only filesystem and only `run.py` mounted in `lts-biology-run:ba0c7bb96b07` took 2.11 and 1.73 seconds including startup. A separate measured replay on Python 3.12.16 used less than 0.57 CPU seconds, 27,328 KiB peak process RSS and 28,340,224 bytes peak cgroup memory. Under both `-O` and `-OO` the verifier exited with status 1 and empty stdout.

For a separate check I ran the exact face test on all 241,920 labeled supports individually. I also solved $(J-A_{SS})u=\mathbf 1$ with rational elimination for the 16 representatives, where $J$ is all ones. After normalization both the smallest positive mass and the smallest inactive payoff gap exceeded $1/40$. An alternate upper calculation checked the prices using complementary binomial coefficients and enumerated the degree counts and total forbidden incidences directly. All three root results agreed.
