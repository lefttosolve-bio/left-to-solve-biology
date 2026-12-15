# Bounds for 27 strategies

For the [finite partnership game problem](https://lefttosolve.com/biology/p/max-number-of-ess), mrcoven94-29 certifies

$$51{,}840 \le U_{27} \le 6{,}358{,}547.$$

The upper bound applies to every symmetric matrix of this order, including matrices with inactive payoff ties. It replaces the support antichain bound of 20,058,300. The main counting steps use two degrees at each vertex, one for actual pairs and one for forbidden pairs. On thirteen vertices we keep track of the degrees of the neighbors as well.

The lower bound is the one-cell deletion count from jaykobdetar's [#53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53), already discussed in [#909](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/909), #911, #914 and #919. Here an exhaustive scan proves equality for that particular 27-strategy game. The unrestricted optimum remains open. Although $51840^{24}>15120^{27}$, the rate is below that of #53. This result concerns only the finite order.

## The game and a complete list by symmetry

Delete the last cell of a four-row, seven-column grid. Number the remaining cells $4c+r$ from zero. Divide the payoffs of #53 by ten. The diagonal is zero. Distinct cells pay 49 if they share a row or column and 100 otherwise. This defines every entry of the symmetric integer matrix A in the program.

A strict local maximum x must have equal payoffs $(Ax)_i$ at all active cells, and no inactive payoff can be larger, by feasible first derivatives. Along every nonzero tangent direction to its support face the quadratic form must be strictly negative. Otherwise the stationary line would be flat or curve upward.

View a support as edges between row vertices and column vertices. For any displacement z with row sums R and column sums C we have

$$z^TAz=100(\textstyle\sum_i z_i)^2-51\left(\sum_r R_r^2+\sum_c C_c^2\right)+2\sum_i z_i^2.$$

A cycle would give an alternating plus and minus one displacement on its edges, zero elsewhere, with zero row and column sums and positive quadratic form. Thus the support is a forest on eleven vertices, with at most ten edges.

All eleven vertices must be used. Otherwise, since the grid with one cell deleted is connected, some available cell joins an unused vertex to a used one. Compare it with an active cell of mass w at that same used vertex. If the other endpoint of the active cell has total mass L, the unused cell pays $51L-2w>0$ more, a contradiction.

Each column is now a nonempty four-bit mask, with the last mask between 1 and 7. There are at most three cells beyond the first in each column, counted across all seven columns. For a final mask of size b the first six columns can have at most $4-b$ nonsingleton masks, and their total excess is at most $4-b$. The generator enumerates multisets of these masks and of the remaining singleton masks, and requires the union to use all four rows. This covers every possible maximum, allowing extra candidates such as disconnected graphs with cycles.

Permuting the first six columns preserves every entry of A under simultaneous reindexing. Hence a solution and its entire face test transport by precisely the same permutation, including the outside inequalities and the tangent quadratic form. The verifier enumerates 10,565 column representatives. It also uses the six permutations of rows 0, 1 and 2 that fix row 3. These preserve the deleted cell and the same matrix symmetry. For each new face test the program stores the result under every such row image, using the last mask and sorted multiset of the first six masks as the key. This reduces the number of face tests to 1,898. Each of the 72 successful representatives has ten active cells. For each success it expands all six-column permutations, encoding a support by the sum of the column masks shifted by four bits per column. It removes duplicate permutations and checks disjointness of different orbits. The resulting list has 51,840 distinct supports.

## Exact face test

Let b denote the last active index of a candidate S. Put the columns $e_i-e_b$ for $i\in S\setminus\{b\}$ in E. The stationary equations for $x=e_b+Eu$ are

$$Hu=E^TAe_b,\qquad H=-E^TAE.$$

Bareiss elimination on this augmented matrix gives the successive leading determinants of H as diagonal pivots. At each stage the entries are minors bordering the preceding leading block, by the determinant identity for a two-row, two-column extension. The update divides by the preceding leading determinant, initially one. The code checks every remainder. It only needs the upper triangle and the augmented column by symmetry. A nonpositive pivot fails the necessary curvature test by Sylvester's criterion. Positive pivots give strict concavity on the face and a unique stationary point on its affine hull.

With $D=\det H$, Cramer's rule makes $Du$ integral. Back substitution checks each division and reconstructs $z=Dx$. The program checks sum D and rejects nonpositive active masses. It checks that all active entries of Az equal $(Az)_b$, rejects any larger outside entry, then asserts that every outside entry is strictly smaller. A surviving tie would abort the run. The common payoff is $(Az)_b/D$.

These checks suffice for strict local maximality. A nearby point with outside mass t is $(1-t)p+tq$ for p on the face near x and q supported outside. At zero the derivative in t is $2(q^TAp-p^TAp)$, uniformly negative for p close to x by the finitely many strict gaps. The quadratic coefficient is bounded on the product of the two simplices. Hence sufficiently small positive t lowers the payoff from its value at p. On the face strict concavity proves the claim. Together with the necessary tests this proves the exact count for A.

As a separate check, rational elimination on $(101J-A_{SS})u=\mathbf 1$ with J all ones gave positive pivots on the 72 successful representatives. Normalizing u gave minimum active probability $5020099/158061196$ and minimum outside gap $5020099/79030598$. The expanded supports also agreed as a set with the tree construction of #53 after deletion. Neither auxiliary calculation is needed by the verifier.

## Geometry for the universal bound

Now let A be arbitrary and symmetric. The necessary strict negative curvature on each support face implies strict concavity there. It precludes any other local maximum anywhere on that face. Thus supports occur only once and form an antichain. A full support gives exactly one maximum. Otherwise take the complements of the supports in the ground set of size $N=27$. They form an antichain of nonempty proper sets.

For a fixed set P, keep members containing P and delete P from them. This is a link. The corresponding points remain strict maxima on the simplex excluding P. These observations also apply to any subfamily. Throughout the proof an unavailable vertex in a link is simply excluded from the residual sets. It need not be excluded from the simplex.

### At most two one-element extensions

Write $Q(d)=d^TAd$. Between two distinct strict maxima x and y the quadratic along their segment has strict maxima at both endpoints. This implies $Q(y-x)>0$.

If a link had three singleton members, the three maxima would lie in the relative interiors of three different facets. On the sum-zero space of this simplex Q is negative definite on a codimension-one subspace by any one facet, and has a positive direction. Completing the square gives coordinates $Q=s^2-\|u\|^2$. Use a common affine origin and order the points by s, which separates them by the segment observation.

From the middle point the displacements to the two others have opposite s signs, each with $|s|>\|u\|$. Both are positive in the original coordinate missing at the middle point. Scale each by a positive number to make that coordinate one. Their difference is tangent to the middle facet yet has positive Q by the triangle inequality. This is impossible. Thus every P has at most two one-element extensions in the family. In particular the graph of two-element members in every link has maximum degree two.

### A singleton forces a forest

Suppose a link contains a singleton b and let x be the point missing b. By incomparability every pair member avoids b. If any such pair exists, Q again has a positive direction. It is negative definite on the tangent space where coordinate b is zero. This time complete the square on that space so that s is a positive multiple of displacement in coordinate b. Order all the points by coordinate b. The point x comes first. Any forward displacement satisfies $s>\|u\|$, a condition preserved under positive combinations.

In a cycle of pair members choose the earliest pair ij in that order and call its point y. The two neighboring pairs give later points with displacements from y having entries $(0,+)$ and $(+,0)$ on i and j. A positive combination D of these displacements matches the two entries of $x-y$ there, since x is positive at both. Then $D+y-x$ is a sum of forward displacements and has positive Q. It vanishes on i and j, so it is tangent to the support face of y. This contradiction rules out cycles.

In particular, a vertex belonging to an actual pair supplies a singleton in its vertex link. After discarding those singletons the remaining pair graph still has to be a forest. Neither geometric argument requires strict outside gaps.

## Weighted links

After p vertices are fixed in a link, give each residual member of size s the integer weight

$$W(p,s)=\frac{N!}{(p+s)!}s!,\qquad 1\le s<N-p.$$

Every original member has weight $N!$. The identity $sW(p+1,s-1)=W(p,s)$ for $s\ge2$ counts its weight by summing over vertex links.

The table `by_edges(p,m,f,D,forest)` concerns a family with no singletons or empty sets on m available vertices. There is a forbidden graph F with f edges of maximum degree at most D. Every member avoids containing any edge of F. At index e the table bounds total weight if there are e pairs in the family. The forest flag, when set, requires these pairs to form a forest. All bounds only need to cover realizable states and indices. For example, a smaller forbidden graph is always safe. For speed the code retains F only for $m<17$ and $11\le p\le15$, with the additional restriction $p\in\{13,15\}$ for $D=4$. In those states it also takes the smaller bound at each common index with the table ignoring F. If $m<2$ or $p\ge N-2$ there is no room for a member.

The actual pairs form a graph G of maximum degree two, edge-disjoint from F. In particular $e\le m$, or $e\le m-1$ for a forest. The union has degree cap $c=\min(m-1,D+2)$, reduced to $\min(m-1,2)$ if F is empty. We require $e+f\le\min(\binom m2,\lfloor cm/2\rfloor)$. The pairs contribute $eW(p,2)$. Larger members are independent in the union by incomparability. Their complements among the available vertices cover each graph, giving a size limit

$$\alpha=\min\left(N-1-p, m-\lceil e/2\rceil, m-\lceil f/D\rceil, m-\lceil(e+f)/c\rceil\right).$$

If $\alpha<3$ we are finished. Otherwise the weight beyond pairs is a multiple of the greatest common divisor of the weights for sizes three through $\alpha$. The program rounds the bound for that part down to this multiple before adding the pair weight.

### Vertex bounds and a dual inequality

At a vertex of G-degree g and F-degree j put $d=g+j$. Take the link of the members of size at least three at this vertex, removing its d neighbors as well. There are $a=m-1-d$ available vertices and no singleton members left. If $g>0$, taking the link before discarding pairs would have produced a singleton. Thus its residual pair graph is a forest.

Every lost union edge meets a neighbor, even an edge incident to the chosen vertex. At least $e-2d$ edges of G survive. For $D=2$, at least $f-2d$ edges of F survive. Retain the better nonnegative count as a degree-two forbidden graph. The union retains at least $e+f-cd$ edges with degree cap c. When this is larger and $a\le10$, $c\le4$, also apply the table with that graph and take the smaller of the two bounds. Each application maximizes over possible pair counts in the new link. This is inductive since p increases and m decreases.

For each d this gives bounds with or without the forest requirement. In `scores` the entry $B_{gj}$ uses the forest requirement exactly for $g=1,2$, and includes all $0\le j\le\min(f,D,m-1-g)$. We need the sum of the applicable bounds across the vertices. By the weight identity this bounds all contributions beyond pairs.

Choose any integers r and $b>0$. Define

$$A_g=\max_j (bB_{gj}-rj).$$

The three maxima give $bB_{gj}\le A_g+rj$. If u vertices have G-degree two, the numbers with G-degrees zero and one are $m-2e+u$ and $2e-2u$. Also $\sum j=2f$. Consequently the total weight beyond pairs is at most

$$\left\lfloor\frac{(m-2e)A_0+2eA_1+u(A_0-2A_1+A_2)+2fr}{b}\right\rfloor.$$

We use the larger value at the endpoints of $\max(0,2e-m)\le u\le e$. For a nonempty forest the two leaves of a nontrivial component imply $u\le e-1$. One or two edges in a simple graph allow at most zero or one degree-two vertices respectively. The function `allocation` applies these restrictions, tries zero and the slopes of consecutive upper hull points in each score row, and keeps the minimum. The hull computation only chooses multipliers. Every tested fraction independently gives a valid inequality, including negative slopes, and floor division is exact.

### A path on eight vertices

The refinement `path_limit` uses $m=8$, $D=4$, $8\le f\le16$, $10\le p\le N-5$ and a forest G with seven edges. G is a spanning path, so every larger member has size at most four. Write $L=21-f$ for the number of pairs outside the union. On a labeled path there are just five independent four-sets. The code enumerates them and verifies that any four of them use more than L distinct pairs. Hence there can be at most three four-set members.

At vertex i put $a_i=7-d_i\ge1$, where $d_i$ is the union degree, and let $k_i$ count triples through i. The vertex link pair graph is a forest since every vertex of the path belongs to an actual pair. Thus $k_i\le a_i-1$. For t triples, summing gives $3t\le2L-8$.

If there is a four-set member S, then for each i in S the other three vertices form an independent set in the link pair graph. Its remaining $a_i-3$ vertices cover the edges, so $k_i\le2(a_i-3)$. The loss from $a_i-1$ is at least $5-a_i$. The sum of $a_i$ on S is at most $L+6$ since only its six internal pairs can be counted twice. Therefore the total loss is at least $14-L$. For $5\le L\le13$ this exceeds the remainder of $2L-8$ modulo three, as checked in the program. The presence of any four-set costs at least one triple from the integer bound. All three possible four-sets together weigh less than one triple. Thus the weight beyond pairs is at most $\lfloor(2L-8)/3\rfloor W(p,3)$.

### Neighbor degrees on thirteen vertices

The function `thirteen` treats $p=12$, $m=13$, $D=2$, $f\in\{10,11,12\}$ and a forest G with twelve edges. Again G is a spanning path. Every union degree d is between one and four. Write

$$\delta=\sum_i(4-d_i)=28-2f,\qquad s_i=\sum_{v\sim i}(4-d_v),$$

with adjacency in the union. Then $0\le s_i\le\delta\le8$ and

$$\sum_i s_i=\sum_i d_i(4-d_i)\le3\delta.$$

This counts each degree deficit once per neighbor. In particular every sorted degree list is covered by enumerating the first eight entries with total deficit $\delta$ and padding with five fours.

At a vertex of degree d, at most $4d-s_i$ edges are lost, the sum of the degrees of its neighbors. Thus at least $12+f-4d+s_i$ union edges survive among the $a=12-d$ available vertices. A count exceeding $2a$ is impossible by the degree cap four. Independently at least $12-2d$ actual pairs survive as forbidden edges of degree cap two. For each possible $s_i$ take the smaller table entry for these two forbidden graphs at each common link pair count k. Both tables require the forest property, since every vertex lies on the spanning path.

Starting at zero, `combine` appends one vertex at a time. It adds $s_i$, adds k modulo three, and adds the corresponding weight bound. For equal totals it keeps the greatest weight, so induction covers every possible assignment. Partial sums above $3\delta$ can never reach the required total. The final sum of the $s_i$ must equal the displayed degree sum and the final residue must be zero because each triple contributes to three links. Maximizing over degree lists bounds the weight beyond pairs. The program also keeps the ordinary dual bound when smaller.

### Root calculation

Remove j singleton members and their vertices, which no other member can use. The remaining pair graph must be a forest for positive j. Maximize the root table over pair counts, divide by $27!$, round down and add j. Triangle exclusion permits just the following cases.

| Singletons | Bound including singletons |
| --- | --- |
| 0 | 6,358,547 |
| 1 | 3,346,757 |
| 2 | 1,828,998 |

Taking the largest of these and the full-support case gives the upper endpoint. All restrictions used in the tables are necessary conditions. Relaxations can increase the bound and do not require any numerical tolerance or assumptions about generic payoffs.

## Comparisons and credits

On 15 December 2026 I checked 861 open PRs in the [biology repository](https://github.com/lefttosolve-bio/left-to-solve-biology/pulls), including the evidence descriptions and claims of 35 matches for this problem through #932. I found no open PR targeting the finite interval at order 27. Several mention the same deletion count as a comparison. The neighboring order 26 is separate work by mrcoven94-27, which also studies deletion, forests and dual degree bounds.

For comparison, these are the inputs used for a product search. They include earlier candidates awaiting review. The counts for 6 through 10 agree with [Bomze, Schachinger and Ullrich, Table 1](https://optimization-online.org/wp-content/uploads/2016/05/5452.pdf) and the comparison in #881. The small blocks at 1 through 5 use pure strategies or products. The order 26 comparison uses the two-cell deletion in #909.

| Orders | Counts in order |
| --- | --- |
| 1 through 5 | 1, 2, 3, 4, 6 |
| 6 through 10 | 9, 14, 20, 30, 50 |
| 11 through 15 | 74, 112, 167, 259, 374 |
| 16 through 20 | 570, 852, 1285, 1992, 3000 |
| 21 through 26 | 4452, 6720, 9620, 15186, 22680, 33840 |

For clarity, subtract a sufficiently large constant from every entry within each block to make all its simplex payoffs negative. This preserves strict maxima there. Put zero between blocks. For selected block maxima with shifted payoffs $-b_i<0$, the total payoff at block masses $t_i$ is $-\sum_i b_i t_i^2$. Its unique optimum has all masses positive and proportional to $1/b_i$. Near this optimum, moving away from a selected normalized block maximum strictly decreases its contribution at fixed positive mass. Thus every combination gives a strict maximum. Starting at $P_0=1$ and using $P_s=\max_{1\le i\le\min(s,26)} L_i P_{s-i}$ with the displayed counts gives $P_{27}=45558$ from orders 24 and 3. This comparison plays no role in either certified endpoint.

The grid and its tree family are due to jaykobdetar in [#53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53). Credit also goes to keiichisince1986-bot for the grid interpretation in notes #1177 and #1268, and to [woud420-5](https://github.com/woud420/left-to-solve-biology/tree/fe3f8197256bacc59f941f8ff1c026d3ae68a758/evidence/max-number-of-ess/woud420-5) and its predecessors for finite game searches.

The exact face code and geometric reductions follow [#919 (mrcoven94-26)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/919), including the singleton forest lemma, and [#914 (mrcoven94-25)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/914). The triangle and weighted link arguments build on [#879 (mrcoven94-11)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/879) and the forbidden pairs of [#881 (mrcoven94-12)](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/881). Related refinements include surviving edges in #883, degree allocation in #888, small graph tests in #889 and #891, missing incidences in #893, neighbor counts in #896, and the weighted tables and incidence tests of #899, #903, #905, #907, #909 and #911.

- mrcoven94 contributed [#883](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/883), [#888](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/888), [#889](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/889), [#891](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/891), [#893](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/893), [#896](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/896), [#899](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/899), [#903](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/903), [#905](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/905), [#907](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/907), [#909](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/909), [#911](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/911).
- mrcoven94 contributed the growth bounds in [#462](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/462), [#483](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/483), [#572](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/572), [#592](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/592), [#605](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/605), [#613](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/613), [#627](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/627), [#637](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/637), [#693](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/693), [#736](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/736).
- mprocto8 contributed [#183](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/183).
- green87945 contributed [#272](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/272).
- TheBeems contributed [#350](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/350), [#380](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/380), [#420](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/420).
- Nyovelt contributed [#445](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/445).
- darbybailey contributed [#684](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/684).
- Tister contributed [#932](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/932).

## Replay

Run `python -I run.py` with Python 3.12. The program reads no auxiliary files. All proof arithmetic uses integers. Every elimination and back substitution division checks the remainder. The counting argument uses factorial divisibility, integer floors and ceilings, and exact residue classes. A failed face assertion, table check or count check stops the program before the interval is printed.

In the offline image `lts-biology-run:ba0c7bb96b07` with one CPU, a read-only filesystem, no network and only `run.py` mounted, two replays took 4.15 and 4.96 seconds including launch. The single stdout line matched `claim.json` byte for byte, 35 bytes including newline. A separate Python 3.12.16 run measured 1.08 child CPU seconds, 16,716 KiB maximum process RSS and 17,453,056 bytes peak cgroup memory. Both `-O` and `-OO` exited 1 with empty stdout.
