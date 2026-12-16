# Finite ESS bounds for 104 strategies

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess), let $U_{104}$ be the largest number of evolutionarily stable strategies of a symmetric rational payoff matrix of order 104. We prove

$$1{,}740{,}808{,}202{,}205{,}761{,}280\le U_{104}\le 95{,}465{,}634{,}247{,}696{,}288{,}710{,}782{,}261{,}055.$$

The integer matrix below has **exactly 1,740,808,202,205,761,280 ESSs**. Its count raised to the 24th power exceeds $15120^{104}$. The upper bound is **93.9696% below** $\binom{104}{52}=1{,}583{,}065{,}848{,}125{,}949{,}175{,}357{,}548{,}128{,}136$, rounded to four decimal places. It applies to all real symmetric matrices, including inactive payoff ties. The exact value of $U_{104}$ remains open.

The construction uses blocks of 50 and 54 strategies. In the second block, changing the integer coefficients for each column mask raises the count from 2,950,442,368 in #993 to 3,002,782,560. The verifier counts all labeled completions of 11,871 feasible patterns and checks 63 representative pairs on the full matrix. The upper calculation uses the signs of pairs and triples in links, exchanges in ordered families and a bound on how many times isolates can occur in triples of an ordered child.

For symmetric payoffs, evolutionary stability is equivalent to strict local maximality. For a feasible unit direction $v$ from $x$, the payoff change at distance $t$ is $2t v^TAx+t^2v^TAv$. The ESS comparison with mutants on this ray requires $v^TAx\le0$ and, in case of equality, $v^TAv<0$. These conditions are necessary for a strict maximum. They suffice uniformly in $v$ because the feasible unit directions form a compact set, defined on the sphere by zero coordinate sum and nonnegative entries off the support. Near directions of equality the quadratic coefficient stays negative. On the compact remainder the linear coefficient is strictly negative and bounded away from zero, and the quadratic coefficient is bounded above.

## The matrix and the mass split

Take $A=\operatorname{diag}(A_{50},A_{54})$ with zero cross entries. The final term in the block formula subtracts $10M$ from every within-block entry. This changes its objective by a constant on its own simplex. The verifier checks that every entry in each block is strictly negative.

For normalized distributions $x,y$ in the respective blocks write their values as $-a,-b$, so $a,b>0$. A point $(t x,(1-t)y)$ has value

$$-at^2-b(1-t)^2=-\frac{ab}{a+b}-(a+b)\left(t-\frac{b}{a+b}\right)^2.$$

Neither endpoint can maximize locally, even if the absent distribution is chosen arbitrarily. In the interior the normalized distributions and the split vary continuously with the point. At a strict local maximum each normalized distribution must maximize strictly in its own block by varying it alone. The split must also equal $b/(a+b)$. Conversely, near a pair of strict maxima, changing either distribution strictly decreases its block value, with positive coefficient for every interior split. With both distributions fixed, any change from the optimal split strictly decreases the value. This proves a bijection.

### Specification of both blocks

Take $T=10^{12}$, $M=10^{51}$. In a block of size $n$, use five rows $i=0,\ldots,4$ and $w$ columns $c=0,\ldots,w-1$. Use the following parameters.

| $n$ | $w$ | Quotas $q$ | Perturbations $\delta$ | Masks in column order |
| ---: | ---: | --- | --- | --- |
| 50 | 16 | 2,2,2,3,3 | 5496,6164,-7364,32560,-36856 | 13,13,14,15,15,19,21,22,22,25,25,25,26,26,26,28 |
| 54 | 18 | 2,3,3,3,3 | -27100,-6600,11900,22900,-1100 | 7,7,13,13,14,14,14,21,21,22,22,25,25,26,26,26,26,28 |

Keep $(c,i)$ when the mask has bit $2^i$ set, ordering cells by increasing $5c+i$. Set

$$Q=wT,\qquad X_i=(q_i+1)T-T/5-\delta_i.$$

Use the integer tables `DATA50` and `DATA54` in `run.py` as part of this specification. In the corresponding table each mask gives the linear offsets $L_{ci}$ in increasing order of the retained rows, followed by $D_{cij}-T$ for pairs $i<j$ of retained rows in lexicographic order. Set $D_{cji}=D_{cij}$ and $D_{cii}=0$. For example, mask 13 in the first table gives linear offsets $(-200000,-197170,-181899)$ on rows $(0,2,3)$ and pair offsets $(-424105,-393705,-372820)$ for $(0,2),(0,3),(2,3)$. With brackets denoting indicators the block entries are

$$(A_n)_{ci,bj}=\frac MT(X_i+X_j)+L_{ci}+L_{bj}-wM([c=b]+[i=j])-w[c=b]D_{cij}-10M,$$

where the term involving $D$ is zero for different columns. The verifier constructs all 10,816 entries and checks integrality and symmetry. The matrix uses the 50 cells of the first block followed by the 54 cells of the second.

Write $R,C$ for the row and column sums of a distribution $x$. Set $R^*=X/Q$ and $C^*_c=T/Q$. Let $D$ be the block diagonal matrix of the within-column entries. Since the coordinates sum to one,

$$\frac{x^TA_nx}{w}=F(x)-M\left(\|R-R^*\|^2+\|C-C^*\|^2\right)+\text{constant},\qquad
F(x)=2L^Tx/w-x^TDx.$$

### All possible supports

There exists a distribution $y$ on the retained cells with the target margins. Below we construct one on each candidate support. For the present argument just one suffices. At a local maximum the derivative towards $y$ is nonpositive, so

$$M\left(\|R-R^*\|^2+\|C-C^*\|^2\right)\le (x-y)^T(L/w-Dx)\le 6T.$$

The last step uses $\|x-y\|_1\le2$, $|L_{ci}|<T$ and $|D_{cij}|<2T$. Each margin error is therefore strictly less than $\epsilon=10^{-18}$. This reasoning works on any face containing its own balanced $y$.

In the bipartite graph whose edges are positive cells, all $w+5\le23$ vertices occur. A cycle would give a two-sided feasible direction alternating in sign along its edges, with no margin change. Its quadratic coefficient in $F$ is positive since each used column contributes twice its positive pair entry. This contradicts local maximality.

For a component on row set $I$ and $b$ columns we have $|\sum_{i\in I}X_i-bT|<23Q\epsilon<T/10$. For one to four rows the unperturbed sum differs from every multiple of $T$ by at least $T/5$. The perturbation is below $T/10$ since $50\max_i|\delta_i|<T$. Thus every component contains all five rows. The graph is a tree with $w+4\le22$ edges.

At least $w-4$ columns are leaves since the sum of the column degrees exceeds $w$ by four. A row cannot meet $q_i+1$ leaf columns because $(q_i+1)T-X_i>T/10$ exceeds the possible combined margin error in units of $1/Q$. As $\sum_i q_i=w-4$, each row has exactly its quota and the other four columns have degree two. Contracting these columns into row pairs gives a tree on the five rows. No two pairs can coincide.

### Counting candidates and solving their faces

The routine `trees` enumerates all four-edge subsets of the ten row pairs connected to row zero, orienting each tree away from zero. There are 125 trees. For every edge choose a distinct labeled column containing its two rows. The other $w-4$ columns must be assigned to single rows. For their set $S$ and remaining quotas $v$, the number of assignments is

$$P(S,v)=\sum_{i\text{ allowed in }c,\ v_i>0} P(S\setminus\{c\},v-e_i),\qquad c=\max S.$$

Use $P(\varnothing,v)=[v=0]$. The routine `leaves` caches this recurrence using a bit mask for $S$. A support determines its tree, its four column choices and its singleton assignment uniquely. Thus the count includes no multiplicity for reordering repeated singleton choices.

Repeated masks give identical columns up to relabeling. For each edge in order, the program chooses a mask and takes the first unused column of that type. It multiplies by the number of unused copies just before taking it. The product counts all distinct labeled placements for that pattern. Permuting copies bijects the remaining singleton assignments and preserves every gap. The count of singleton assignments itself always uses labeled columns.

For any such assignment construct $y$ in units of $1/Q$. Each leaf has mass $T$ in these units. Start each row's remaining demand at $X_i-q_iT$. Process tree edges in reverse order. On the column for parent $a$ and child $b$ put the child's remaining demand $z$ on $b$ and $T-z$ on $a$, subtracting the latter from the parent's demand. The routine `options` checks $T/10<z<T-T/10$ and zero residual demand at the root. These amounts are independent of the singleton assignment. The positive candidate count thus also proves the existence used above.

On a tree, deleting an edge separates two components. In either one the sum of row margins minus the sum of column margins equals the edge mass up to sign, since internal edges cancel. Hence for any vector $v$ supported on the tree each entry is bounded in absolute value by 23 times the Euclidean norm $s$ of its combined margin vector. Thus $|v^TDv|\le 2T(22\cdot23)^2 s^2$. If $v\ne0$ then $s>0$. Since $M>2T(22\cdot23)^2$, the objective is strictly concave on the face.

The maximum on this closed face exists and is unique. Applying the derivative estimate there and using the same cut identity, each entry differs from $y$ by less than $23\epsilon<T/(10Q)$. All active entries are therefore positive. Denote this stationary distribution by $x$. It remains to test the inactive cells.

### Exact gap test shared by many supports

For a distribution $p$ define

$$g_{ci}(p)=T L_{ci}-Q\sum_j D_{cij}p_{cj}.$$

This is $Q$ times the residual payoff from $F$ (half its gradient). Up to an additive constant independent of the cell, the payoff $(Q/w)(A_np)_{ci}$ is

$$g_{ci}(p)-QM(R_i(p)-R_i^*)-QM(C_c(p)-C_c^*).$$

For an edge $a\to b$ assigned to column $c$, set $u_0(p)=0$ at the root and recursively put

$$u_b(p)-u_a(p)=g_{cb}(p)-g_{ca}(p).$$

At $p=x$ the active payoffs agree, so $u_i(x)$ equals $QM(R_i(x)-R_i^*)$ up to a common additive constant. With active row $a$ and inactive row $i$ in the same column the true scaled payoff gap is therefore

$$g_{ca}(x)-g_{ci}(x)+u_i(x)-u_a(x).$$

The verifier evaluates this expression at $y$ instead. Each column has at most two positive entries. Replacing $x$ by $y$ changes any $g$ by less than $4TQ\cdot23\epsilon$. The potential difference uses the path between the rows, of length at most four. Including the local difference gives at most ten terms, so the total gap error is strictly below $10\cdot4TQ\cdot23\epsilon<T$. This comparison is checked with integers.

For a singleton column with active row $a$ the local difference at $y$ is $T(L_{ca}-L_{ci}+D_{cia})$. The program takes the minimum over all such choices, then subtracts the range of $u(y)$. This lower bound exceeds $T$ for every placement with completions. In the four paired columns it computes the minimum gap directly. This minimum is either greater than $T$ or less than $-T$ for every feasible placement. A negative result excludes every completion by a positive inward derivative. A positive result certifies all completions by strict inactive gaps and strict concavity on the active face. Indeed any feasible direction moving outside the face then has negative first derivative, and every nonzero face direction has negative quadratic coefficient.

The pattern columns below count trees with their ordered choices of paired column masks, before labeling. Only patterns with a completion are included. The final two columns include all multiplicities.

| Block | Patterns | Passing patterns | Labeled candidates | Labeled ESSs |
| ---: | ---: | ---: | ---: | ---: |
| 50 | 8,199 | 7,653 | 611,503,392 | 579,731,688 |
| 54 | 3,672 | 3,426 | 3,133,606,384 | 3,002,782,560 |

By the mass split bijection the number of ESSs is

$$579{,}731{,}688\cdot3{,}002{,}782{,}560=1{,}740{,}808{,}202{,}205{,}761{,}280.$$

### Additional representative checks

For each tree the first passing pattern supplies a possible representative. The program groups these by the two sorted lists of row degrees, one for quota two and one for quota three. It solves one face per profile, nine in the first block and seven in the second. These checks supplement the placement tests above. No symmetry between different column masks is assumed.

For each such support choose its last index $b$ and let $E$ have columns $e_i-e_b$ for the other active indices. The stationary point $x=e_b+Eu$ satisfies

$$Hu=E^TA_ne_b,\qquad H=-E^TA_nE.$$

Bareiss elimination on the augmented matrix gives the successive leading minors of $H$ as pivots by the bordered minor identity. Symmetry permits updating only the upper triangle and the right hand side. Every division checks its remainder. Positive pivots verify positive definiteness by Sylvester's criterion. Back substitution recovers $(\det H)x$ in integers. The program checks the sum, exact positive support, equality of active payoffs and strict inequalities at all inactive entries of the corresponding shifted block.

Divide the integer vector and the negative of its common active payoff by their joint gcd. For the resulting representatives $x,y$ let $-u,-v$ be the corresponding active payoffs. The concatenation $z=(vx,uy)$ has common active payoff $-uv$. For all $9\cdot7=63$ choices the verifier computes $Az$ directly, checks the 42 positive entries of $z$, checks equality on those entries and checks strict inequalities on the remaining 62. Dividing by the sum of $z$ gives the normalized optimum for that pair of faces. These direct solves supplement the uniform proof for all completions.

## Geometry for the upper bound

Now $A$ is arbitrary and symmetric. Write $Q(v)=v^TAv$. On the support face of a strict local maximum the first derivative in every tangent direction is zero and $Q$ is negative definite on that tangent space. Otherwise there is a flat or upward curving line. Strict concavity on the face precludes any other local maximum there, even on its boundary. Thus supports are unique and incomparable. For distinct maxima $x,y$ we also have $Q(y-x)>0$, since a quadratic with strict local maxima at both ends of a segment must curve upward.

Use the complements of supports as members of an antichain. A link at $P$ keeps members containing $P$ and removes $P$ from each. The points are still strict maxima on the simplex with the coordinates of $P$ fixed to zero. Taking subfamilies is always allowed. Restricting the available vertices for missing sets does not require any more coordinates to be fixed to zero.

### Ordering and separation

Call a family ordered if the points can be ordered so every nonempty positive combination of forward displacements has positive $Q$. This property passes to subfamilies and links since the same displacements are used. A singleton member makes the family ordered. Indeed, if there is another point, $Q$ on the sum-zero space has a positive direction and is negative definite on the codimension-one subspace tangent to that singleton's facet. Completing the square gives coordinates $Q=s^2-\|u\|^2$. Use a common origin and order by $s$. For every forward difference $s>\|u\|$, a condition preserved by positive combinations. Families of size at most one need no comparison.

Fix an interior point $y$ in the order, with missing set $S$. Every other point $x$ has positive total mass on $S$ by incomparability. Restrict $x-y$ to $S$ and divide by that mass to get a probability vector. The convex hull of the earlier vectors is disjoint from that of the later vectors. Otherwise subtract the earlier convex combination of the full normalized displacements from the later one. The result has positive $Q$ by the order, yet vanishes on $S$ and is tangent at $y$.

Strictly separate the two compact convex hulls, for example by the perpendicular bisector of a shortest segment joining them. Since the vectors have sum one, absorb the threshold into the linear functional. It is positive on earlier vectors and negative on later ones. Partition $S$ into $B,C$ by putting positive coefficients in $B$, negative coefficients in $C$ and assigning zeros arbitrarily. Both parts are nonempty. No earlier member contains $B$ and no later member contains $C$. At the first point take $B$ empty, $C=S$, and at the last take the reverse, using incomparability.

In particular singletons must be endpoints. Every link has at most two singleton members, so linking at one vertex shows the graph of pair members has maximum degree two. An interior pair has one vertex entering, absent from all earlier members, and one leaving, absent from all later members. If there is a singleton, reverse the order if necessary to put it first. The earliest edge of a hypothetical cycle is interior because a singleton precedes it and the rest of the cycle follows it. The other cycle edge at its leaving vertex would then occur later, a contradiction. Thus the pair graph is a forest in that case.

## Counting by weight

Put $N=104$. At depth $p=|P|$ assign each residual member of size $s$ the integer weight

$$W(p,s)=\frac{N!\,s!}{(p+s)!},\qquad 1\le s<N-p.$$

Initially every member has weight $N!$. For $s\ge2$ the identity $sW(p+1,s-1)=W(p,s)$ counts its weight by summing over all its vertex links.

The tables count members of size at least two on $m$ available vertices. For a fixed pair count $e$ we bound their total weight. The ordered table returns all such bounds indexed by $e$, and the general table returns their maximum, using the reduced weights at depths 48 through 53 defined below. Only realizable cases need to be covered. For $m<2$ or $p\ge N-2$ the weight is zero. Otherwise we include $eW(p,2)$ directly. All recursive links increase $p$ and decrease $m$.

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

The routine `occurrences` caches this bound by depth, vertex count and exchange count. Outside the indicated depth range the ordered table uses a vertex bound. At a vertex of pair degree $g$, the link of larger members avoids the $g$ neighbors. The incident pairs supply $g$ singleton witnesses. The order passes down even if $g=0$, so the score is the maximum entry of `ordered(p+1,m-1-g,g)`. Use the occurrence bound alone for $42\le p\le57$. Elsewhere sum the vertex scores by the degree calculation below.

### Retaining forbidden edges across several links

The routine `general(p,f)` counts weight on all $m=N-p$ remaining vertices. Besides the graph $G$ of actual pairs, keep a simple graph $F$ of $f$ forbidden pairs. It has two properties.

1. No current member contains an edge of $F$.
2. The link at either endpoint of each edge of $F$ is ordered.

Initially $F$ is empty. We discard it outside depths 48 through 53, which only weakens the requirements. The graphs are disjoint, so $e=|G|\le\min(m,\binom m2-f)$. For $m=3$ only pairs can contribute. Otherwise, for each vertex $v$ let $g,j$ be its degrees in $G,F$, respectively. To bound the contribution from larger members take their link at $v$.

* If $g>0$, the incident pairs become singleton witnesses. If $g=0$ and $j>0$, the second property of $F$ supplies the order. In both cases the larger members in this link avoid all $g+j$ neighbors by incomparability or the first property. Use the maximum of `ordered(p+1,m-1-g-j,g)` after the adjustment below. No forbidden edges need to be passed to this ordered calculation.
* If $g=j=0$, use the general child bound, called `free` in the code. All edges of $G\cup F$ survive the link. The old prohibitions still hold and incomparability forbids every actual pair in a larger member. Each endpoint of an edge of $G$ had an ordered link because that link included a singleton. For an endpoint of an edge of $F$ we already had an ordered link. Linking there and at $v$ commutes, and an order passes to subfamilies and links. This proves the second property for the whole union.

At depths 47 through 52 pass just $G$ to the free child, using `general(p+1,e)`. Elsewhere the child discards the graph. At depths 48 through 53 use $J=2$ for $f>0$, since the retained graph has maximum degree two. Use $J=0$ when $f=0$. The code sets `width` to $J+1$. Allowing $j>f$ in the local maximizations only enlarges their domains.

### Transferring weight between two orders of linking

Use outgoing coefficients $\alpha_p$ at depths 47 through 52, in order,

$$(8,26,\beta(e),27,21,14)/32,\qquad
\beta(e)=\begin{cases}60&3\le e\le7,\\48&8\le e\le14,\\32&\text{otherwise}.\end{cases}$$

Elsewhere $\alpha_p=0$. The function `boost` computes $\beta$. The incoming coefficient at depth 50 is $\beta(f)/32$, since precisely the previous pair graph was retained. The target bounded by `general(p,f)` counts pairs in full. For each member of size $s\ge3$, sum $W(p+1,s-1)$ over its vertices, multiplying a summand by $1-\alpha_{p-1}$ when that vertex has positive forbidden degree. This target is integral because the verifier checks divisibility by 32 for the child weights at depths 49 through 54. The ordered table always bounds ordinary weight.

Call a vertex free if $g=j=0$. Use the child target for its link. At other vertices use the ordered child bound $x$ at pair index $k$. Put $Z=W(p+1,2)$. Before relaxing the coefficients, the expression to bound for the unranked score $R_{gj}(k)$ is the ceiling of

$$ (1-\alpha_{p-1}[j>0])x + \alpha_p[g>0](x-kZ). $$

The first term applies the current discount. The second compensates for the discounts taken inside free children. Fix a member $S$ of size $s\ge4$ where $\alpha_p>0$. A child discount requires first linking at a free $v\in S$ and then at $u\in S$ of positive forbidden degree in that child. Its forbidden graph is exactly $G$, so $g_u>0$ here. Each such discount equals $\alpha_p W(p+2,s-2)$. Linking first at $u$ adds

$$\alpha_p W(p+1,s-1)=(s-1)\alpha_p W(p+2,s-2),$$

enough for every choice of $v$. Triples become pairs and incur no child discount. Thus the two terms account separately for incoming and outgoing transfers, including when both degrees are positive. For the unranked estimate the code increases the depth-49 outgoing numerator to 60 and decreases the depth-50 incoming numerator to 32. Both changes give upper bounds since $x\ge kZ\ge0$. With these changes the score is nondecreasing in $x$ at fixed $k$. The ranked estimate below uses the actual coefficients and treats negative terms separately. The unranked calculation in `adjusted` uses one ceiling on the net adjustment. The refinement below can reduce the second term by bounding the number of free choices for $v$.

If a free vertex has a known ordered link, we may also use its ordinary ordered bound since its incoming discount vanishes. If the current family itself is ordered, its ordinary ordered bound covers its target. This proves the induction step once the vertex scores are summed.

### Allocating vertex degrees

Write $B_{gj}$ for `free` if $g=j=0$ and for $\max_k R_{gj}(k)$ otherwise in the general calculation. In the ordered calculation use the original child scores. The degree calculation applies both here and in the ordered recursion with $f=J=0$.

If $u$ vertices have actual degree two then the numbers of vertices of degrees zero, one and two are $m-2e+u$, $2e-2u$ and $u$. We have $\max(0,2e-m)\le u\le e$. A nonempty forest has at least two leaves, reducing the upper endpoint to $e-1$. The same reduction applies to any simple graph with one or two edges.

For integers $r,d$ with $d>0$ put $H_g=\max_j(dB_{gj}-rj)$ over the allowed range $0\le j\le J$. Since the forbidden degrees sum to $2f$, the weight beyond pairs is bounded by

$$\left\lfloor\frac{(m-2e)H_0+2eH_1+u(H_0-2H_1+H_2)+2fr}{d}\right\rfloor.$$

Take the larger endpoint value in $u$. For $f>0$ the function `allocation` tries the three slopes $(B_{gJ}-B_{g0})/J$ for $r/d$ and takes the smallest bound. When $f=0$, only $j=0$ is possible and no slope is needed. Each choice is valid separately. The ordered table uses $f=0$ and the same degree calculation.

## A sign restriction on triples

The additional bound in `sharp` is used at depths 47 through 54 with $m=N-p$ and $e\ge3$. We work in the current simplex after linking, so a pair or triple means a residual missing set. Call vertices incident to the pair graph $G$ nonisolates. Only the counted members are needed here.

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

Rank the negatives by decreasing absolute value and the nonnegatives by decreasing value. Break ties arbitrarily.

For the first $l$ negatives the sum of degrees is at least $E_l=l+\max(0,l-a)$, since there are only $a$ leaves. Every neighbor has value strictly above the absolute value of negative number $l$. Each neighbor can serve at most two edges. If $l>a$, some negative in this prefix has two distinct neighbors. Consequently at least

$$n_l=\max\left(1+[l>a],\left\lceil E_l/2\right\rceil\right)$$

nonnegatives exceed this threshold. These lower bounds are nondecreasing, so checking $n_h\le P$ suffices when $h>0$.

By the claim, in nonexceptional triples the possible partners of negative number $l$ are limited to the other negatives, the last $P-n_l$ nonnegatives and the isolates. Nonnegative number $r$ can use only negatives with $n_l<r$ and the isolates. The code forms these respective bounds on partner counts,

$$h-1+P-n_l+c,\qquad |\{l:n_l<r\}|+c.$$

For each nonisolate, the triples through it give edges in a forest in its link because it has a singleton witness. Restricting to nonexceptional triples preserves the forest. With at most $z$ partners this gives at most $\max(0,z-1)$ edges. This gives the caps $r_v=\max(0,z-1)$ on nonexceptional triple counts in each of the two rank lists.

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

Use $r_v$ for each nonisolate's cap on nonexceptional triples and $k_v$ for the total number of triples through it. Let $D$ be the number of isolates with positive diagonal and $d_v$ the number of exceptional triples through nonisolate $v$. Counting their incidences gives

$$\sum_{v\text{ nonisolated}}\max(0,k_v-r_v)\le \sum_{v\text{ nonisolated}} d_v\le 3a+4D.$$

Indeed each leaf can account for one exceptional triple contributing at most three incidences. Each positive-diagonal isolate accounts for at most two, each with at most two nonisolated vertices. Degree-two vertices cannot have exceptional triples at their own endpoints.

Put $Z=W(p+1,2)$. With no leaves take $t=\lfloor3Z/2\rfloor$ at depth 49 and $t=Z$ elsewhere. With leaves take $t=\lfloor 4Z/5\rfloor$. For $f=0$ use $w=0$. Otherwise try $w=\lfloor iZ/20\rfloor$. For positive incoming numerator $v$ use $i=5v,7v,10v,13v$, adding $15v$ at depth 51. At depth 50 when $3\le f\le14$ replace this list by $160,176,192,208,224,240,256,288$. When $v=0$ use $i=11$. Each price is valid separately.

### Limiting the compensation by exchanges

At a nonisolate $u$ with $g=1$ or $2$, write $r=r_u$, $k=k_u$, and let $d$ be the number of exceptional triples through it. The rank argument supplies a set of at most $r+1$ vertices containing every possible nonexceptional partner and **all isolates**. This holds even when the partner count is zero, since the cap was truncated at zero. In particular the set contains every free vertex. Keep the entire set for this argument, even if some isolates are unavailable in the child.

The $k-d$ nonexceptional triples yield pair members of that ordered link. The $g$ singleton witnesses occupy endpoints, so at least $k-d+g-2$ of these pairs are interior. Select all such interior pairs for exchanges. Each lies entirely in the partner set. Every child member of size at least three can contain at most

$$r+1-(k-d+g-2)=r+d+3-g-k$$

vertices from that set. Indeed, within the set omit the entering vertices initially and replace each leaving vertex by its entering vertex in order. The same argument as for the ordered table works with only these selected pairs. At every position the intersection with the partner set must fit the current slots. This also covers a negative lower bound on the number of exchanges.

Write $R=r+d$. We have $k\le R$ by the forest bound. For a parent member of size $s\ge4$ the fraction of its $s-1$ other vertices that are free is at most

$$\eta_g(R,k)=\min(3,c,R+3-g-k)/3.$$

Here $c=m-e-a/2$ counts all isolates, including all free vertices. Consequently in the adjusted score we may multiply the compensation term by $\eta_g(R,k)$ before taking the ceiling. This pays for all the free choices in the two-link calculation. The additional estimates below bound the same term. We allow $R$ to stop at $m+2$. Since $k\le m-1-g$, at $R=m+2$ we have $R+3-g-k\ge6$ and only the global isolate count is used below. If this truncation is used, $R-r\le d$ still holds.

### Pricing sides by their numbers of isolates

Fix the ordered child at a nonisolate $u$ of the parent pair graph. Write $Y=x-kZ$ for its weight beyond pairs, first using actual weight for $x$. A child member $T$ of size $s\ge3$ with $r$ parent isolates requires compensation at most $\alpha_p(r/s)W(p+1,s)$. Indeed only free vertices can induce a discount in the opposite order, and a particular choice costs $\alpha_p W(p+2,s-1)$. Let $B_*$ be six times the weight to be compensated before multiplication by $\alpha_p$. The exchange bound gives $B_*\le 6\eta_g(R,k)Y$.

We can also count the compensation one isolate at a time. Put $m=N-p$. In the ordered link at $u$ there are at most $m-1-g-j$ available vertices. For a particular parent isolate $v$ still available, take just the members of size at least three containing $v$, then remove $v$. The resulting family is ordered by inheritance, has sizes at least two and uses at most $m-2-g-j$ vertices. Its ordinary weight is exactly the sum of $W(p+1,s)/s=W(p+2,s-1)$ over these members before removal. We may omit all singleton witnesses. An unavailable isolate contributes zero. Thus

$$B_*\le 6c\max\big(\texttt{ordered}(p+2,m-2-g-j,0)\big).$$

The two possible orders of linking need no extra multiplicity here. Each occurrence is indexed by the choice of $v$ and the child member that contains it.

### Counting isolate subsets during exchanges

For a third bound let $L=\min(c,R+3-g-k)$. When $L=0$ no compensation is needed. We use the following calculation for $1\le L\le5$. At depth 50 with $6\le L\le c\le12$ we also use it with the relaxed limit $L=c$. In the exchange argument the partner set includes every isolate. Thus at most $L$ isolates are present in the current set at any step. Each isolate is present over at most one interval of steps, since it enters at most once, leaves at most once and cannot reenter after leaving.

Use the universe of $M'=N-p-2$ vertices obtained by removing $u$ and one of its pair neighbors. All $c$ isolates remain. Every child member of size at least three lies in this universe by incomparability. Separate it into its first and last sides by the ordered argument. A side with $a'$ isolates and $b'$ others has type $(a',b')$. Each first side occurs for the first time as a subset here and each last side occurs for the last time. This includes an empty side at an endpoint. We use the same capacity $n(a',b')$ in either direction.

* If $a'=0$ use $\binom{M'-c}{b'}$.
* If $(a',b')=(1,0)$ use $L$. A singleton first side cannot have entered at a preceding selected pair, as the pair would contain it. Thus it was present initially. The reverse argument uses the final set.
* For the remaining types use

$$n(a',b')=\left(\binom L{a'}+(c-L)\binom{L-1}{a'-1}\right)\binom{M'-c}{b'}.$$

Indeed order the isolates by the start of their presence intervals, breaking ties arbitrarily. For a co-occurring subset, all earlier elements are present when the last one starts. Subsets drawn from the first $L$ isolates have the first binomial bound. Each later isolate is last for at most $\binom{L-1}{a'-1}$ choices. Allow arbitrary choices among the other vertices. This proves the displayed bound even if some isolates never occur in a member.

For each $d=2,3,4$ (only $3,4$ for $L\ge6$) pay $dY$ toward $B_*$, independently of the exceptional count denoted by $d$ earlier. For a member of size $s$ with $r$ isolates it remains to pay at most the positive part of $(6r/s-d)W(p+1,s)$. For two side types $(a',b'),(u',v')$ put $r=a'+u'$ and $s=r+b'+v'$. Whenever $r\le L$, $b'+v'\le M'-c$, $s\ge3$ and $6r>ds$, the routine `limited` constructs nonnegative prices satisfying

$$y_{a'b'}+y_{u'v'}\ge\left\lceil(6r-ds)W(p+1,s)/s\right\rceil.$$

A positive deficit implies $b'+v'<(6-d)L/d$, which explains the cutoff in the code. Process types in decreasing lexicographic order of $(n(a',b'),a',b')$. Set each price to the smallest nonnegative integer that covers the constraints with previously priced types and with itself. Each required inequality is checked when the later price is chosen. The two directions of occurrence give

$$B_*\le dY+2\sum_{a',b'}n(a',b')y_{a'b'}.$$

### A separate bound when at most one isolate fits

Suppose $L=1$. Write $m'=N-p-1-g-j$ for the available vertices of the ordered child, $h=\max(0,k+g-2)$ and $K=m'-h$. The singleton witnesses stand outside these vertices. Among large child members (size at least three), in each direction we can charge at most $K$ singleton occurrences and at most

$$C=c(K-1)+h$$

pair occurrences meeting an isolate. Use first and last occurrences among large members, counting slots for singletons as in the earlier end calculation. The verifier uses this bound for $K\ge3$.

To prove the pair bound, exchange at **all** interior pair members, say $h'\ge h$ of them. With no large member the bound is immediate. Otherwise $K'=m'-h'\ge3$. The current set has at most one isolate at each step. Indeed the selected interior nonexceptional pairs in the partner set already leave at most one slot there when $c>1$. Adding more exchanges cannot enlarge the current set at any cut in the order. A vertex is excluded before its entering exchange or after its leaving exchange, and these exclusions persist when additional pairs are selected. When $c=1$ the assertion holds directly.

Each isolate initially present or entering later accounts for at most $K'-1$ pairs at that time. Each entering nonisolate creates at most one new pair meeting an isolate. Every pair in a large member is initially present or is created on entry of its later vertex. Thus the count is at most $c(K'-1)+h'\le C$ since $c\ge1$. The same exchanges give $K'\le K$ singleton slots.

Start by paying $6Y$ toward $5B_*$. For a large member of size $s$ with one isolate the remaining requirement is at most $(30/s-6)W(p+1,s)$, positive only for triples and quadruples. Put

$$P=\left\lceil 3W(p+1,4)/2\right\rceil,\qquad S=4W(p+1,3)-2P.$$

The code checks $S\ge P\ge0$. Charge $P$ for each required pair occurrence meeting an isolate and $S$ for each singleton occurrence. An interior large triple containing an isolate has at least one singleton charge and both its isolate pairs charged. For a split into one and two, the pairs containing the singleton are charged in one direction and the other pair in the opposite direction. An empty side charges all subsets in its direction. An interior large quadruple containing an isolate has at least one isolate pair charged, whether its smaller side is empty, a singleton or a pair. These charges cover $4W(p+1,3)$ and $3W(p+1,4)/2$ respectively. Members with no isolate need no payment.

When there are at least two large members, the first and last each use at least three singleton slot occurrences in their respective direction. Each needs at most $4W(p+1,3)$, so at each end we can deduct $E'=3S-4W(p+1,3)$ from the capacity bound. With at most one large member use $4W(p+1,3)$ directly. This gives

$$B_*\le\left\lceil\frac{6Y+\max(4W(p+1,3),2(KS+CP-E'))}{5}\right\rceil.$$

### Sharing the calculation for many isolates

At transfer depths group the isolate counts into singletons below seven and ranges $[7,8],[9,10],[11,12],[13,16],[17,19],[20,M']$. For a range $[c_-,c_+]$ use $c_+$ for upper bounds on isolates and independently use $M'-c_-$ for other vertices in the side capacities and size restrictions. This allows every actual choice. For slots below six the slot count stays unchanged by grouping. For the relaxed larger limit in the side calculation, allow all $c_+$ isolates. With one slot use $c_+$ in $C=c(K-1)+h$. The code keeps the actual count for rank caps and summing vertex contributions.

### Two refinements of the ordered weight

We now detail how `adjusted` can lower the ordinary ordered estimate for $x$ before computing the compensation. Here $k$ counts pairs in the ordered child. Define

$$n=m-1-g-j,\qquad h=\max(0,k+g-2),\qquad K=n-h,\qquad w_s=W(p+1,s).$$

Select $h$ interior child pairs, including exceptional ones if needed. In these two refinements assume $K\ge4$. Use $s_0=\min(6,R+3-g-k)$ for the slot argument before taking the minimum with $c$. For a nonisolate of degree two in a graph without leaves, every exceptional triple through it has to be exceptional at an isolate. Such a triple adds at most one vertex outside the partner set. Consequently the union of endpoints of all $k$ pairs is contained in the partner set plus at most $d$ further vertices.

**Removing forbidden pairs.** For $c<20$ use this at depths 49 through 52 when $a=0$. After excluding the $g+j$ neighbors, at least $e-2(g+j)$ edges of $G$ survive, since the linked vertex itself now has no incident edges. Incomparability excludes them from every large child member. Some may already be absent from the $D_2$ possibilities. Both endpoints of such an absent edge must participate in exchanges, because any nonparticipating vertex is present throughout, and every vertex is present at some step. At most $2h$ vertices participate, so at most $2h$ edges can be absent, by the maximum degree of two.

When $a=0$ and $s_0<6$ we have $R=r+d$ with no truncation. The pool of at most $r+1$ partners includes all $c$ isolates. By the observation about exceptional triples, at most $r+1-c+d=k+s_0+g-2-c$ participants can be nonisolates. Bound absent edges by the smaller of $2h$ and this number. The program floors the latter number at zero for formal ranks. Write $D$ for the resulting bound, using $2h$ alone otherwise.

This gives $L_0=\max(0,m-c-a/2-2(g+j)-D)$ forbidden pairs in the list of possibilities. This deduction and the earlier saving of $\lceil h/2\rceil$ unused pairs apply together. In that proof, uncharged pairs appearing in large members cannot be forbidden. Each unused group around a leaving or entering vertex has $K-1\ge3$ pairs, of which at most two are forbidden, so at least one other pair remains. The program checks that the ordered estimate equals the occurrence estimate including the pair weight. It can thus replace it by

$$\max(kZ+w_3,\ x-L_0 t_2),$$

where $t_2$ is the child pair price. The first term retains the case of at most one large member. For a grouped count, replacing $c$ with $c_+$ can only weaken the loss. Indeed when $s_0<6$ the combination $c+D$ is $\min(c+2h,\max(c,k+s_0+g-2))$, nondecreasing in $c$. Otherwise $D=2h$ is independent of $c$.

**One path of exchanges.** At depths 49 through 52 take $a=0$, $g=2$ and $s_0=1$, regardless of $c$. Then $k=R=r+d$. By the same pool argument, at most $k+1$ vertices support the $k$ pairs. If $k>0$, a forest of maximum degree two with this property is a single path. All $k$ pairs are interior because both ends of the order are occupied by singletons. The exchange argument within the path leaves room for only one path vertex at a time. When $k=0$ designate any one available vertex as the path. There are $K-1$ vertices outside it.

Put $b'=2w_5\le w_4$. In doubled units assign price $2w_3$ to each singleton, $b'$ to each pair and an additional $2(w_4-b')$ to each pair entirely outside the path. Keep the original prices for subset sizes at least three. An empty or singleton side covers its member by singleton charges. A two plus two split uses at least one outside pair, and a two plus larger split pays at least $2w_5$. If both sides have size at least three, the original higher prices already cover the member. At each end of the large members we can deduct two singleton charges when there are at least two large members, since at least three are available and one suffices. Thus an independent upper bound for $x-kZ$ is

$$(2K-4)w_3 + b'D_2 +2(w_4-b')\binom{K-1}{2}+\sum_{i\ge3}t_iD_i.$$

This also covers a single large member since $K\ge4$. Use the smaller of the available bounds.

### Bounding triple incidences at isolates

Here is another bound on $B_*$ when $1\le c\le12$. Use $c_+$ from the grouping above, taking $c_+=c$ for a singleton range. Set $L=\min(c_+,s_0)$ when $s_0<6$ and $L=c_+$ otherwise. Work in the ordered child of a nonisolate. Let $K=m-1-g-j-\max(0,k+g-2)$. There are at most

$$D=\max(1,2K-4)$$

members of size three in this child. Indeed restrict attention to these triples while retaining the exchanges. A triple between the first and last triples charges at least one singleton slot occurrence because its separating sides have sizes one and two. The first and last consume at least three each in their respective directions. There are only $2K$ occurrences, proving the bound when there are at least two triples.

Summing over the parent isolates, the number of triple incidences is at most

$$P=D+2\left(\binom L2+(c_+-L)(L-1)\right).$$

A triple with $r$ isolates contributes at most $1+\binom r2$. Each isolate pair occurs in at most two triples since linking at the pair gives singleton members. The expression in parentheses bounds the number of isolate pairs that can coexist during exchanges, by the interval argument for isolate subsets.

Let $n=m-2-g-j$ and $Z'=W(p+2,2)$. In the second link at an isolate, keeping only original child members of size at least three, each original triple containing it becomes a pair. For $d=3,4$ the function `intercept` computes

$$I_d=\max_i(4\,\mathrm{ordered}(p+2,n,0)[i]-diZ').$$

Thus four times the second link weight is at most $I_d+diZ'$ if it contains $i$ pairs. An unavailable isolate contributes zero and $I_d\ge0$ by the zero-pair entry. Sum over isolates and use the incidence limit to obtain

$$B_*\le\left\lceil6(c_+ I_d+dPZ')/4\right\rceil.$$

Each slope is valid separately. This estimate uses the joint limit on the pair counts instead of maximizing each second link independently.

### Combining the transfer estimates

For this paragraph let $x=kZ+Y$ denote the actual child weight. Write $A_0=32\alpha_p[g>0]$ and $B_0=32\alpha_{p-1}[j>0]$ for the outgoing and incoming numerators. The required score before rounding, multiplied by 192, is

$$6(32-B_0)(kZ+Y)+A_0 B_*.$$

Each upper bound on $B_*$ is nondecreasing in $Y$. Use the smallest available, including the separate isolate link estimate for $1\le c\le12$. Let $H$ denote this bound evaluated at the upper estimate for $Y$. If $B_0\le32$, simply insert both upper estimates and take the ceiling after dividing by 192.

At depth 50 the ranked calculation can have $B_0>32$. Put $u=\min(3,c,s_0)$. When $u=0$, $B_*=0$ and the part beyond pairs is nonpositive. Otherwise $B_*\le2uY$, so

$$A_0B_*-6(B_0-32)Y\le\left(A_0-3(B_0-32)/u\right)B_*\le\max(0,A_0-3(B_0-32)/u)H.$$

Round this last bound up to an integer, add $6(32-B_0)kZ$, and round up after division by 192. This uses the exact pair contribution even when its coefficient is negative. In unranked estimates the defaults 6 and 60 allow full compensation and skip the extra deductions. The relaxed incoming and outgoing coefficients described above suffice there. At depth 49 the caller passes `charge_at` the numerator selected by $e$, and at depth 50 it uses $f$.

### Maximizing over ranks

For each $R$ let $P_g(R)$ maximize $R_{gj}(k,R)+wj$ over allowed $j,k$ with $k\le R$. For each $g,j$ separately, `by_degree` first forms prefix maxima with the slot argument set to 6 before limiting the isolate count by $c$. This suffices whenever $k\le R-g-3$, since then $R+3-g-k\ge6$. It recomputes the remaining indices from $\max(0,R-g-2)$ through $R$ within the available row, using the slot argument $R+3-g-k$ before the isolate limit. Processing $R$ in descending order preserves the shorter prefix until used. At depths with no outgoing transfer the prefix maxima alone suffice. The routine `ranked` takes the maximum over $j$ after adding $wj$. A zero floor in the prefix calculation is harmless even for negative contributions. With the nonzero leaf flag at depths 49 through 52 there are no path or forbidden-pair refinements, so the slot argument matters only up to $H=\max(2,\min(6,c_+))$, taking $c_+=c$ for an ungrouped count. In these cases recomputation can start at $\max(0,R+4-g-H)$ and is empty if this exceeds $R$.

Three shortcuts in `by_degree` preserve this bound. At depths 49 through 52 with no leaves, only the degree-two scores enter the sum, so the other array is unused. At depth 50, the incoming rate has no effect for $j=0$. For $j>0$ the score before adding $wj$ is at most zero if $B_0-32\ge A_0$, since $B_*\le6Y$. The same holds if $c=0$ and $B_0\ge32$. The zero floor covers these cases directly.

Finally use

$$V_g(r)=\max_{r\le R\le m+2}\{P_g(R)-t(R-r)\}.$$

A backward sweep in `ranked` takes the maximum of $P_g(r)$ and $V_g(r+1)-t$ where the latter exists. For the actual vertex this bounds its required contribution plus $wj$ minus $td$. The sum of these exceptional incidence counts $d$ is at most $3a+4D$ by the same endpoint count above, including exceptions at vertices whose total triple count is already within their cap.

With no leaves, `cycle_charge` maximizes $\sum_v V_2(r_v)$ by a short recurrence for each $h$. First use the formal baseline $n_l=l+1$ at every rank, even where the last rank must saturate. The negative cap is then $m-3-l$ and the nonnegative cap at rank $u$ is $\max(0,c-1+\min(h,\max(0,u-2)))$. A saturation at $l$ raises the negative cap by one. It changes the count $|\{l:n_l<u\}|$ only for $u=l+1$, if that rank exists, giving new cap $\max(0,c-1+l)$. Thus the two changes in $V_2$ give an additive gain $g_l$, with no overlap between different indices.

Let $A_l$ be the best total gain through rank $l$, starting with $A_{-1}=A_0=0$. Skipping $l$ gives $A_{l-1}$, while taking it gives $A_{l-2}+g_l$ because consecutive saturations are forbidden. Exclude the second option at $1$ and $P-1$ and the first option at $l=P$. The variables `prev,curr` store consecutive optima. Maximizing the baseline plus the final gain over $h$ covers all cycle cases.

Only $h=\lfloor e/2\rfloor-1,\lfloor e/2\rfloor$ are needed in this cycle calculation. To extend a shorter list to length $l=h+1\le\lfloor e/2\rfloor-1$, keep the previous saturations and append an unsaturated rank. The new $P=e-l$ is at least $l+2$, so no previous saturation becomes forbidden. The first $P$ nonnegative caps cannot fall. The discarded last cap was at most $\max(0,c+l-2)$ and the new negative cap $m-3-l$ is at least this large. Monotonicity of the scores proves dominance.

With leaves, `leaf_caps` uses only the largest $h$ satisfying $\min(2P,P+b)\ge e$ and either $h=0$ or $n_h\le P$, where $P=a+b-h$. Both tests become harder as $h$ increases. To see why this suffices, allow the $a$ leaves to occupy any ranks across the two lists. Increase the formal number of negatives from $k-1$ to $k$ and write $P=a+b-k$ for the new number of nonnegatives. The old negative caps stay fixed because their formula is $\max(0,m-2-n_l)$. The first $P$ nonnegative caps cannot decrease since their counts of eligible negatives can only rise. The discarded last nonnegative has cap at most $\max(0,c+k-2)$. The new negative has cap

$$\max(0,m-2-n_k)\ge\max(0,m-2-P)=\max(0,c+k-2).$$

Assign the discarded rank's degree to the new rank. The code checks that both arrays $V_1,V_2$ are nondecreasing, so this change cannot lower the sum. Repeating proves the reduction without assuming the final sign pattern is realizable. For the resulting combined list, sum $V_2$ and add the $a$ largest differences $V_1(r)-V_2(r)$, even if some are negative. This maximizes over assignments of exactly $a$ leaves. Denote the nonisolate bound in either case by $H$.

### A second estimate for two leaves

For $a=2$ the $e+1$ nonisolates form one path and possibly some cycles. We take the smaller of the previous estimate and the following one from `path_charge`. The first $l$ negatives have at least $2l-2$ incident edges and therefore at least $l-1$ distinct neighbors. If there are exactly $l-1$, both leaves must be in this prefix and both degrees of every neighbor are used. Call this a saturation. It is impossible at $l=1$ and cannot happen twice consecutively, since the next negative needs two fresh neighbors.

Use $n_l=l$ except at saturations, where $n_l=l-1$. First give every rank the degree-two score. Before saturation gains the negative cap is $m-2-l$ and the nonnegative cap at rank $u$ is $\max(0,c-1+\min(h,u-1))$. A saturation at $l\ge2$ raises the former by one and, if $l\le P$, raises the nonnegative cap at rank $l$ by one. There is no overlap among the changed ranks. The same recurrence for nonconsecutive gains applies, allowing the final saturation to be optional even if forced. The correction for the two leaves is at most $2\max_r(V_1(r)-V_2(r))$, independent of the pattern.

Since $h-1\le P=e+1-h$, we have $h\le\lfloor(e+2)/2\rfloor$. It suffices to start the loop at $\lfloor(e+1)/2\rfloor$. When extending a shorter list to length $l\le\lfloor(e+1)/2\rfloor$, take the new rank unsaturated. The old negative scores stay fixed and the surviving nonnegative caps cannot decrease. The new negative cap $m-2-l$ is at least the discarded cap $\max(0,c+l-2)$ because $e+1\ge2l$. This proves the reduction for this second estimate.

### Saturation with several leaves

At depths 49 through 52 for $2\le a\le e/2$, use the following estimate in place of the preceding leaf calculations. Put $P=e+a/2-h$. Use the baseline neighbor bound

$$n_l=\max(\lceil l/2\rceil,l-a/2).$$

The first term uses the minimum degree one, and the second counts at least $2l-a$ incidences. For $l\ge a$, attaining $l-a/2$ requires every leaf in the negative prefix and exhausts both degrees of each neighbor. Thus the next negative needs two fresh neighbors. Such saturations cannot be consecutive. At each nonsaturation for $l\ge a$ we can increase the baseline by one. These increases preserve monotonicity of the neighbor bounds and affect disjoint ranks. Each lowers the corresponding negative cap by one and also lowers the nonnegative cap of rank $l-a/2+1$ by one if that rank exists, subject to truncation at zero.

First maximize the baseline sum by the unrestricted assignment of $a$ leaves as in `part`. For each affected cap $r$, deduct at least

$$\min_{g=1,2}\left(V_g(r)-V_g(\max(0,r-1))\right)$$

if the prefix does not saturate. Write $d_l$ for the sum of these losses at index $l$. The routine `many_leaves` calculates the minimum loss consistent with no two consecutive saturations. Start both variables at zero. For $l=a,\ldots,h$, simultaneously replace

$$(\mathrm{paid},\mathrm{best})\gets(\mathrm{best}+d_l,\min(\mathrm{best}+d_l,\mathrm{paid})).$$

The first value requires a nonsaturation at the last index, while the second allows either ending. Subtract the final second value from the baseline. This is safe for every assignment of degrees.

The condition $h-a/2\le P$ implies $h\le h_* =\lfloor(e+a)/2\rfloor$. It suffices to try $h_*$ and $h_*-1$. Extend any shorter list by one negative at a time through $h_*-1$, keeping its old changes and choosing a nonsaturation at each new index $l\ge a$. The new neighbor bound fits in $P=e+a/2-l$ since $l-a/2+1\le P$ there. Below $a$ the baseline also fits by $a\le e/2$. As above, the surviving nonnegative caps cannot fall and the new negative cap dominates the discarded nonnegative cap. This extension is on the actual lists of caps before applying the relaxed degree assignment and loss calculation.

### Summing over vertices

An isolate with $j>0$ has an ordered link by inheritance. An isolate with positive diagonal also has an ordered link, even when $j=0$. For these use the unranked ordered score plus $4t$ to cover possible exceptions. All other isolates have $j=0$ and can use the unrestricted score. Thus a common isolate bound is

$$I=\max\left(\mathrm{free},\max_{0\le j\le J}\left(4t+wj+\max_k R_{0j}(k)\right)\right).$$

On summing, the forbidden degrees contributed $2fw$. The subtractions at nonisolates are at most $t(3a+4D)$, and the $D$ positive-diagonal isolates already supplied $4tD$. Hence the bound beyond pairs is

$$H+3at+cI-2fw.$$

For each degree count take the minimum of the price bounds from `charge_at` and the coarse bound below. The code may stop trying prices once the value including pairs is at most the running maximum, since further minimization cannot change that maximum. Add the pair weight, maximize over degree counts and include the ordered case with at most one positive eigenvalue. The initial running maximum in `sharp` includes the best bound already obtained for earlier pair counts in `general`. Including this value cannot change the final maximum. The routine `sharp` can skip a degree count if the sum of pair weight and $a\max_j B_{1j}+b\max_j B_{2j}+c\max_j B_{0j}$ is already covered by its running maximum. This coarse bound allows every vertex its best forbidden degree independently.

Finally `general` takes the smaller of the original degree bound and this refinement for each eligible pair count, then the maximum over pair counts. It skips the refinement when the original bound is already covered by an earlier count. All calls to child links increase depth, and the same-depth ordered case uses only the separate ordered recursion.

## Root calculation

A full-support maximum is unique by strict concavity. Otherwise remove the $b$ singleton members and their vertices. All other members avoid those vertices by incomparability. Use `general(0)` for $b=0$ and the maximum entry of `ordered(0,104-b,b)` with the retained witnesses for $b=1,2$. Divide by $104!$, round down and add $b$.

| Singletons | Bound including singletons |
| --- | ---: |
| 0 | 95,465,634,247,696,288,710,782,261,055 |
| 1 | 20,241,806,017,379,679,132,823,465,001 |
| 2 | 12,037,330,964,631,259,284,128,154,002 |

Before rounding the zero-singleton value is $5629085679146295505901247825473705182697521/58964523972480$. The verifier checks this identity by cross multiplication. Its floor is the largest entry, giving **95,465,634,247,696,288,710,782,261,055** as the universal upper bound. The proof uses weak derivative inequalities at inactive coordinates throughout.

## Credits

The block construction and code adapt the order-100 certificate #1053. We use the order-50 masks from #986 with the coefficients of the order-101 companion #1055, and the order-54 masks from #993 with new mask-dependent coefficients. The upper proof and code adapt the order-102 companion #1056, including the transfer depending on the pair count and the treatment of multiple leaves. We add the joint estimate on triple incidences at isolates and change the depths, grouping and subset calculation. Earlier sources include #1052 and #988. Other companion bounds include orders 94 (#1046), 96 (#1054), 100 (#1053) and 101 (#1055). The order-95 companion (#1049) supplies the additional exchange deductions, the negative-coefficient approach and the extension of saturation counting to several leaves. We also used the order-97 companion (#1048) for the calculation by forbidden degree. The exploratory work for orders 95 through 97 informed the comparison of isolate prices and exchange bounds. The order-91 certificate (#1038) developed the block calculation, sign argument, exchanges and link transfers. The order-93 calculation (#1044) supplied the pricing of pairs meeting an isolate when only one fits. Related results cover orders 92 (#1043), 90 (#1042), 89 (#1041), 88 (#1037), 87 (#1036), 86 (#1035), 85 (#1034) and 84 (#1033).

Another nearby result covers order 99 (#1050). The proof and program draw on the order-83 certificate [#1030](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1030), including its mass split, mask-dependent checks, ordered-family exchanges, forest bounds and transfer calculation. Related row and column calculations include #963, #993 and #1024. Related constructions include #983, #994 and #1019. Earlier upper calculations include #1018 and #1023. Nearby finite results include #1016, #1017, #1020, #1021, #1025, #1026, #1027, #1028 and #1029.

The upper argument builds on the order-69 proof and verifier [#1013](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1013). Related finite results include order 68 [#1012](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1012), order 67 [#1011](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1011) and order 66 [#1010](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1010). The upper calculation adapts the order-67 proof and code for the three transfers and the slot argument. Related calculations include order 65 [#1008](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1008), order 64 [#1007](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1007), order 63 [#1006](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1006) and the order-61 proof and verifier [#1002](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1002). Related finite certificates include order 62 [#1005](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1005), order 60 [#1001](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1001), order 59 [#1000](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1000), order 58 [#999](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/999), order 57 [#998](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/998) and order 56 [#995](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/995).

The proof and verifier also draw on the order-53 certificate [#990](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/990), the order-51 work [#988](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/988) and the order-50 certificate [#986](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/986). The two-link adjustment builds on order 54 [#993](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/993) and order 55 [#994](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/994). The order-52 certificate [#987](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/987) addresses order 52. The order-49 certificate [#985](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/985) uses five rows and payoff adjustments. Earlier finite certificates include order 47 [#982](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/982) and order 46 [#981](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/981).

The grid construction follows [jaykobdetar #53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53). The margin estimate, tree classification, face checks and ordered exchange use [#957](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/957). The separation, subset prices and joint degree method build on [#958](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/958) and [#960](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/960). The incomplete grids use [#962](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/962) and [#964](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/964). The sign restriction comes from [#963](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/963), the first and last large member calculation from [#967](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/967) and the degree split from [#968](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/968).

The proof and verifier adapt the order 38 certificate [#970](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/970), the row reward and exchange savings of [#969](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/969), and the cycle profiles of [#972](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/972). The order-40 proof and verifier [#973](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/973) are a basis of the upper bound, including inherited orders, accumulated forbidden edges and leaf assignments by rank. Order 41 is treated in [#974](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/974). The order-42 certificate is [#975](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/975). The order-44 proof and verifier appear in [#978](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/978). Neighboring orders 43 and 45 appear in [#977](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/977) and [#980](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/980).

The proof builds on the grid and joint degree work in [#954](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/954) and [#953](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/953), the singleton forest argument in [#919](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/919), and the earlier link bounds in [#914](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/914). The finite series includes #879 for geometric exclusions, #881 for forbidden pairs, #883 for surviving edges, #888 for degree allocation and refinements in #889, #891, #893, #896, #899, #903, #905, #907, #909 and #911. Other finite constructions include #183, #272, #684 and #932. Related growth work includes [#996](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/996), #350, #380, #420, #445, #462, #483, #572, #592, #605, #613, #627, #637, #693, #736 and [#952](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/952).

## Replay and cross-checks

Run `python -I run.py` on Python 3.12. The verifier uses only standard library integer arithmetic. Its sole output is

    {"interval": ["1740808202205761280", "95465634247696288710782261055"]}

A separate enumeration used Prüfer words for the trees, cut sums for the paired masses, distinct labeled columns and forward polynomial multiplication for the singleton counts. It reproduced the labeled totals, including 31,771,704 rejected candidates in the first block and 130,823,824 in the second.
A second upper calculation checked the subset price inequalities for every side size, enumerated pair counts at each enlarged rank directly, and used a separate recurrence that tracks the previous neighbor bound for cycle prefixes. It reproduced the rational value at the root and all three rounded cases.

The offline replay used Python 3.12.16 in `lts-biology-run:ba0c7bb96b07`, with one CPU, no network, a read-only filesystem and only `run.py` mounted. It took 8.48 seconds including launch. The 71 stdout bytes matched `claim.json` exactly. Both `-O` and `-OO` exited with status 1 and empty stdout. A separate instrumented replay under the same limits measured 0.68 CPU seconds and 20,748 KiB peak RSS through the lower calculation. The full calculation used 5.40 CPU seconds, 9.34 seconds elapsed and 51,084 KiB peak RSS.
