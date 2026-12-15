# A finite bound for 26 strategies

For the [partnership game problem](https://lefttosolve.com/biology/p/max-number-of-ess), mrcoven94-28 certifies

$$33{,}840 \le U_{26} \le 3{,}266{,}505.$$

The upper bound is less than 32 percent of the Sperner bound 10,400,600. It applies to every symmetric payoff matrix, including games with ties outside a maximizing support. The calculation keeps several disjoint graphs of forbidden pairs, distinguishes forests from general pair graphs, and uses integer dual multipliers for their combined degrees.

The lower bound matches the two-cell deletion count discussed in [#907](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/907) and [#909](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/909). For the integer matrix below we also prove that these are all its strict local maxima. The verifier checks $33840^{24}>15120^{26}$. The exact value of $U_{26}$ remains open. This result makes no claim of improving the asymptotic rate.

## The matrix and its supports

Use the four rows and seven columns of [jaykobdetar, #53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53), deleting cells $(0,5)$ and $(1,6)$. Number the remaining cells from zero by column, then by row. For $M=10^6$ put

$$A_{(r,c),(s,d)}=[(r,c)=(s,d)]-M([r=s]+[c=d]).$$

Here brackets denote indicators. The large penalty for unequal margins will let us prove exhaustion.

A column mask records its active rows by bits. Use the four singletons and three different pairs covering the four rows. The pairs form a tree since three distinct edges with a cycle would miss a row. Choose an ordered pair of these seven masks for columns 5 and 6, respecting the two deletions. The remaining five masks are all distinct. This gives 282 representatives and $282\cdot5!=33{,}840$ supports.

The verifier checks that the four adjacent swaps of the first five columns are permutations preserving every matrix entry. They generate the whole permutation group of these columns. A permutation transports the stationary vector, permutes all its payoffs and carries the supporting tangent space isometrically to the new one. Thus each exact face check certifies its full orbit. The code expands all the masks and checks their size and distinctness individually.

### Exact face test

For a representative S take its last index b, let E have columns $e_i-e_b$ for $i\in S$ other than b, and write $x=e_b+Eu$. Equal active payoffs give

$$Hu=E^T A e_b,\qquad H=-E^T A E.$$

Bareiss elimination on the augmented system computes successive leading principal minors as pivots. This follows by the bordered minor identity, which gives each new entry as the pivot times the old entry minus the two cross entries multiplied together, divided by the previous pivot (initially one). Symmetry permits updating just the upper triangle and the right side. Every remainder must vanish. Positive pivots imply positive definiteness by Sylvester's criterion, giving strict negative curvature on the face and uniqueness of its stationary point.

With $D=\det H$, back substitution recovers $Du$ in integers. The code checks that $z=Dx$ has sum D, is positive exactly on S and zero elsewhere, and that $Az$ is constant on S and strictly smaller everywhere else. The common payoff is $(Az)_b/D$.

Strict concavity gives a strict maximum on the face. A nearby point with outside mass t is $(1-t)p+tq$ with p on the face and q supported outside. At zero the payoff derivative is $2(q^TAp-p^TAp)$, uniformly negative for p near x by the strict gaps. The second order coefficient is bounded on the product of the two simplices. Thus sufficiently small positive t lowers payoff relative to p.

### Why this matrix has no further maxima

Write R and C for the row and column sums of a local maximum x. There is a feasible y with uniform margins. Put $1/7$ in cell $(1,5)$ and $1/7$ in cell $(0,6)$ and distribute each row's remaining mass up to $1/4$ equally over the first five columns. The directional derivative toward y gives $(y-x)^TAx\le0$. Therefore

$$M\left(\sum_r(R_r-1/4)^2+\sum_c(C_c-1/7)^2\right)
\le \|x\|^2-x^Ty\le1.$$

All margins are within $1/1000$ of uniform. Regard active cells as edges of the bipartite graph on rows and columns. Every vertex occurs. A component with a rows and b columns has equal total mass on its two sides. Thus $|a/4-b/7|\le11/1000<1/28$, forcing $7a=4b$ and connectivity. A cycle would admit a nonzero alternating perturbation u preserving all margins, feasible in both directions for small steps. Then $u^TAu=\|u\|^2>0$, impossible. Hence there are exactly ten active edges.

At most three columns can have degree greater than one. Two singleton columns at the same row would require mass at least $2(1/7-1/1000)>1/4+1/1000$. Consequently there are exactly four singleton columns, one per row, and the others have degree two. Removing the singleton leaves and contracting each degree-two column to an edge gives the tree on four rows above. Every possible support has therefore passed the exact test.

## Universal upper bound

At a strict local maximum, stationarity holds on its supporting face and the quadratic form $Q(v)=v^TAv$ is negative definite on that face's tangent space. Otherwise a line through the point would be flat or curve upward. Strict concavity on that face excludes another local maximum anywhere on it. Thus supports occur at most once and form an antichain. Also $Q(y-x)>0$ for distinct strict maxima x and y, since the quadratic along their segment has strict maxima at both ends.

Take complements of supports. A link at P retains members containing P and deletes P from each. The associated points remain strict maxima on the simplex excluding P. We may work with any subfamily of them. When counting in a link, vertices discarded because they appear in no retained member need not be deleted from the geometric simplex.

### Two geometric restrictions

At most two members extend any P by one vertex. Indeed, in its link three singleton members would give three points on distinct facets. On the sum-zero space Q is strictly negative on a codimension-one subspace by the first facet and has a positive direction by the segment argument. By diagonalization it has coordinates $s^2-\|u\|^2$. Order the three points by s relative to a common origin. The pairwise differences have $|s|>\|u\|$, so this is a strict ordering.

The displacements from the middle point to the others have opposite s signs. Each increases the coordinate missing at the middle point. Scale both positively to make that increase one. Their difference has positive Q by the triangle inequality, but lies in the tangent space of the middle facet, a contradiction. In particular the graph of pair members in any link has maximum degree two.

The forest lemma of [#919](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/919) gives more. If the link contains a singleton, its pair graph is acyclic. Let x miss only coordinate b. All pair members avoid b by incomparability. If any exist, diagonalize as above, now completing the square on the negative definite subspace where the b displacement vanishes. This makes s a positive multiple of the b displacement. In the ordering by b, x comes first.

Suppose a cycle exists. Let y correspond to its earliest edge ij. The two neighboring edges yield later points, one missing i and containing j, the other missing j and containing i. Both displacements from y satisfy $s>\|u\|$. Their entries in coordinates i,j are respectively $(0,+)$ and $(+,0)$. A positive combination D can therefore match the i,j entries of $x-y$. Both D and $y-x$ satisfy $s>\|u\|$, as does their sum. Yet $D+y-x$ is tangent to the face of y. This proves the contradiction. Neither geometric argument requires strict inactive gaps.

### Weighted links with several forbidden graphs

Set $N=26$. The full-support case contributes at most one. Otherwise all complements are nonempty and proper. With p vertices fixed give each residual member of size s weight

$$W(p,s)=N!\,s!/(p+s)!.$$

Every root member weighs $N!$. For $s\ge2$, $W(p,s)=sW(p+1,s-1)$, so summing its contributions in all its vertex links counts its weight exactly.

Consider families with no empty or singleton members on m available vertices. Suppose every member avoids containing an edge of any of several pairwise edge-disjoint forbidden graphs, each of maximum degree two. F lists their positive edge counts. At index e, the two rows of `table(p,m,F)` bound total weight for e actual pair members, first in general and second when the actual pair graph G is a forest. Impossible cases may be overestimated. If $m<2$ or $p\ge N-2$ only the empty family is possible.

Write $f=\sum F$, $B=\sum_{g\in F}\min(2,g)$ and $c=\min(m-1,2+B)$. The graph G has maximum degree two and shares no edge with the forbidden graphs. The union has degree cap c. Thus $e\le m$, $e+f\le\binom m2$ and $2(e+f)\le cm$. For a forest $e<m$ when m is positive. Pair weight is $eW(p,2)$.

Larger members are independent in the union by incomparability. Their complements among the m vertices cover every graph separately and the union. Thus their size is at most

$$\alpha=\min\left(N-1-p,\ m-\left\lceil\max(\{e\}\cup F)/2\right\rceil,\ m-\left\lceil(e+f)/c\right\rceil\right).$$

If $\alpha<3$ we are finished. Otherwise take a vertex of union degree d and actual degree j in G. Link the larger members at that vertex, retaining $r=m-1-d$ available vertices after excluding all its neighbors. The residual sizes are at least two. Every lost union edge meets a neighbor, including edges at the vertex itself. A graph with g edges therefore retains at least $\max(0,g-2d)$ edges, still with degree at most two. This applies to G as well. Any retained subgraphs remain edge-disjoint. The code keeps up to three of these lower bounds, dropping constraints in selected ranges to limit runtime. The thresholds only weaken the bound.

If $j>0$, an actual pair gives a singleton in this vertex link before discarding the smaller members. Its remaining pair graph must be a forest. Thus the recursive forest row applies for positive j, even if some vertices have since been excluded. Otherwise use the general row. This justifies the recursion by induction on the number of available vertices.

### Counting triple incidences

With no forbidden graph, or one forbidden graph with $m\ge10$ and $\min(e,f)\ge m-2$, use `residue_bounds`. Record the numbers of vertices of actual degree j and forbidden degree k at index $3j+k$, with both degrees between zero and two. Without forbidden edges k is zero. For t vertices of actual degree two the counts of degrees zero, one and two are

$$(m-2e+t,\ 2e-2t,\ t),\qquad \max(0,2e-m)\le t\le e.$$

With one forbidden graph, `patterns` assigns multiplicities to the nine types. The initial deficits from degree two are $2(m-e)$ and $2(m-f)$. Each occurrence uses $2-j$ and $2-k$ respectively. Every type before the last uses at least one unit in total, so its multiplicity cannot exceed the sum of the remaining deficits. Fill the last type $(2,2)$ only when both deficits are zero. This enumerates all realizable histograms, possibly with extras. For a nonempty forest require at least two leaves in G.

Each vertex uses the recursive row for $d=j+k$ selected by j. Its row index counts pairs in the link, hence triples through that vertex. The index sum must be divisible by three. Take maxima separately in the three residue classes of each row. Starting with weight zero in class zero, combine the classes by adding indices modulo three and maximizing the sum of weights at each residue. The finite negative initial entries for the other classes and zero defaults for missing classes can only introduce extra options. Every real assignment begins in class zero and ends there. The final class-zero maximum bounds the weight beyond pairs.

### Integer dual bound for other states

For each union degree d let $L_0(d)$ be the maximum of its general link row, and $L_1(d)=L_2(d)$ the maximum of its forest row. For any integer $\lambda$ set

$$z_j=\max_{j\le d\le\min(c,j+B)}(L_j(d)-\lambda d).$$

Any vertex of actual degree j lies in this range. Since the sum of union degrees is $2(e+f)$, the weight beyond pairs is at most

$$2(e+f)\lambda+(m-2e+t)z_0+(2e-2t)z_1+tz_2.$$

For each multiplier, `allocate` maximizes this affine expression in t at the two endpoints above. With a nonempty forest, two leaves reduce the upper endpoint to $e-1$. The code takes the minimum of bounds from selected integer slopes of the two link tables, using zero as a fallback. Each multiplier is independently valid. There is no assumption of dual optimality.

In either calculation the weight beyond pairs is a multiple of the greatest common divisor of $W(p,s)$ for $3\le s\le\alpha$. Round down to that multiple and restore the pair weight.

### Root calculation and comparisons

There are at most two singleton complements. Remove them and their vertices by incomparability, using the forest row if any singleton occurred. Divide by $26!$, round down and restore the singletons.

| Singleton complements | Bound including them |
| ---: | ---: |
| 0 | 3,266,505 |
| 1 | 1,726,415 |
| 2 | 885,032 |

For scale, let $a_k$ count complements of size k. The LYM inequality and the separate extension bounds $ka_k\le2\binom{26}{k-1}$ alone permit 7,478,526 members. Take $a_k=\lfloor 2\binom{26}k/(27-k)\rfloor$ for $11\le k\le16$, zero elsewhere. The LYM sum is at most $36177/40040$. This is a comparison with the numerical relaxation only.

## Credits and scope

The immediate predecessors are [#919 (mrcoven94-26)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/919) and [#914 (mrcoven94-25)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/914). The segment argument, singleton forest lemma, Bareiss face test and weighted link approach above adapt those submissions. [#881](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/881) introduced the forbidden graph parameter in this series and [#879](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/879) is an earlier source of the finite verifier and geometric exclusion. [#883](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/883) used surviving edges and [#888](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/888) allocated degrees. The refinements in [#889](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/889), [#891](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/891), [#893](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/893), [#896](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/896), [#899](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/899), [#903](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/903), [#905](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/905), [#907](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/907), [#909](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/909) and [#911](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/911) include small residual graphs, divisibility, leaf counts and counting through links.

The lower construction credits [#53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53) for the grid, tree supports and column symmetry. The deletion comparison was already recorded in [#907](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/907). [Bomze, Schachinger and Ullrich, Table 1](https://optimization-online.org/wp-content/uploads/2016/05/5452.pdf) supplies the published benchmark. Other finite work includes mprocto8 [#183](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/183), green87945 [#272](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/272), darbybailey [#684](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/684), Tister [#932](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/932) and the [woud420-5 section search](https://github.com/woud420/left-to-solve-biology/tree/fe3f8197256bacc59f941f8ff1c026d3ae68a758/evidence/max-number-of-ess/woud420-5). Related growth-rate work includes TheBeems [#350](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/350), [#380](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/380), [#420](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/420), Nyovelt [#445](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/445) and mrcoven94 [#462](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/462), [#483](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/483), [#572](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/572), [#592](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/592), [#605](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/605), [#613](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/613), [#627](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/627), [#637](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/637), [#693](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/693) and [#736](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/736).

On 15 December 2026 I checked [open PRs for this problem](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls?q=is%3Apr+is%3Aopen+max-number-of-ess), 35 matches through #932, and the local evidence directory. I found no separate submission targeting order 26. The earlier finite series covers orders 10 through 25. This comparison includes candidates awaiting review.

## Replay and cross-checks

Run `python -I run.py` with Python 3.12. The verifier uses only the standard library, reads no files and performs integer arithmetic throughout. Its only output is `{"interval": ["33840", "3266505"]}` (35 bytes with newline).

With only `run.py` mounted in the offline, read-only, one-CPU image `lts-biology-run:ba0c7bb96b07`, two ordinary replays took 3.71 and 13.60 seconds including startup. Two separate instrumented replays used at most 3.49 CPU seconds, 15,564 KiB peak process RSS and 16,498,688 bytes peak cgroup memory. Both `-O` and `-OO` exited with status 1 and empty stdout.

For supplementary checks I ran the face test individually on all 33,840 masks. I also solved $(5M J-A_{SS})u=\mathbf 1$ by rational elimination on each representative, where J is all ones. All pivots were positive. After normalizing u, both the smallest active probability and the smallest inactive payoff gap in matrix units exceeded $3571/100000$. A second calculation of the upper endpoint enumerated joint degree counts by their margins, used full sums of link indices in place of the three residue classes and checked all integer degree splits in the dual calculation. It returned the same upper endpoint.
