# Finite ESS bounds for 113 strategies

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess), let $U_{113}$ be the maximum number of evolutionarily stable strategies over rational symmetric payoff matrices of order 113. We prove

$$65{,}389{,}034{,}915{,}050{,}291{,}200\le U_{113}\le42{,}576{,}430{,}225{,}224{,}186{,}366{,}214{,}660{,}684{,}618.$$

One explicit integer matrix has **exactly 65,389,034,915,050,291,200 ESSs**. The verifier checks $65389034915050291200^{24}>15120^{113}$. The upper bound is **94.501497% below** $\binom{113}{56}=774{,}327{,}632{,}846{,}470{,}705{,}223{,}111{,}406{,}467{,}256$, rounded to six decimal places. It applies to every real symmetric matrix, including games with inactive payoff ties. The exact value of $U_{113}$ remains open.

The construction uses two labeled copies of a complete four-row grid and one restricted five-row grid. We count the 28-cell grid once and square its count. In the 57-cell grid, exact payoff comparisons rule out 573,461,616 of the 10,628,966,688 candidate supports. We also solve five representative faces and test all twelve combinations on the full matrix.

The upper proof uses sign restrictions on triples, forest bounds on incidences, exchanges in ordered families and transfers between consecutive links. Two refinements at the central depths are important here. We charge a five-element member across several orders at once, and rule out a long path of exchanges by comparing the dual coordinates along that path. The program checks finite price inequalities and evaluates the resulting upper recursion. The geometric arguments are given below.

For symmetric payoffs, evolutionary stability is equivalent to strict local maximality. For a feasible unit direction $v$ from $x$, the payoff change at distance $t$ is $2t v^TAx+t^2v^TAv$. The ESS comparison with mutants on this ray requires $v^TAx\le0$ and, in case of equality, $v^TAv<0$. These conditions are necessary for a strict maximum. They suffice uniformly in $v$ because the feasible unit directions form a compact set, defined on the sphere by zero coordinate sum and nonnegative entries off the support. Near directions of equality the quadratic coefficient stays negative. On the compact remainder the linear coefficient is strictly negative and bounded away from zero, and the quadratic coefficient is bounded above.

## The integer matrix

Take $A=\operatorname{diag}(H_{28},H_{28},H_{57})$ with cross entries zero. Write $H$ for one block, $r$ for its number of rows and $w$ for its number of columns. Set $T=10^{12}$ and $M=10^{51}$. Number rows and columns starting at zero. Retain $(c,i)$ if bit $2^i$ is set in the mask of column $c$. List the retained cells in increasing order of $r c+i$.

For $H_{28}$ take $r=4$, $w=7$, $q=(1,1,1,1)$ and $\delta=(0,0,0,0)$. All seven masks are 15. All linear entries and pair offsets are zero.

For $H_{57}$ take $r=5$, $w=19$, $q=(3,3,3,3,3)$ and $\delta=(6264,-2796,-16836,10824,2544)$. In order the masks are

$$7,13,13,13,13,14,14,19,19,19,21,21,22,25,26,26,26,26,28.$$

Put $Q=wT$ and $X_i=(q_i+1)T-T/r-\delta_i$. The tables `DATA28` and `DATA57` in `run.py` complete the specification. Each mask has one tuple of $L_{ci}$ in increasing retained row order and a second tuple of $D_{cij}-T$ for retained pairs $i<j$ in lexicographic order. Set $D_{cji}=D_{cij}$ and $D_{cii}=0$. For example mask 7 has linear entries $(22020,-38265,-42000)$ and pair entries $(T+165750,T+146175,T+75525)$ for pairs $(0,1),(0,2),(1,2)$. With brackets for indicators, use

$$H_{ci,bj}=-wM+\frac MT(X_i+X_j)+L_{ci}+L_{bj}-wM([c=b]+[i=j])-w[c=b]D_{cij},$$

where the last term vanishes for distinct columns. The constant shift makes all three blocks entrywise negative and preserves all internal payoff differences. We verify the construction directly, including the choice of $M$ for both grids.

Write $R,C$ for the row and column sums of a distribution $x$. Set $R^*=X/Q$ and $C^*_c=T/Q$. Let $D$ be the block diagonal matrix of the within-column entries. Since the coordinates sum to one,

$$\frac{x^THx}{w}=F(x)-M\left(\|R-R^*\|^2+\|C-C^*\|^2\right)+\text{constant},\qquad
F(x)=2L^Tx/w-x^TDx.$$

### All possible supports

There exists a distribution $y$ on the retained cells with the target margins. Below we construct one on each candidate support. For the present argument just one suffices. At a local maximum the derivative towards $y$ is nonpositive, so

$$M\left(\|R-R^*\|^2+\|C-C^*\|^2\right)\le (x-y)^T(L/w-Dx)\le 6T.$$

The last step uses $\|x-y\|_1\le2$, $|L_{ci}|<T$ and $|D_{cij}|<2T$. Each margin error is therefore strictly less than $\epsilon=10^{-18}$. This reasoning works on any face containing its own balanced $y$.

In the bipartite graph whose edges are positive cells, all $w+r$ vertices occur. A cycle would give a two-sided feasible direction alternating in sign along its edges, with no margin change. Its quadratic coefficient in $F$ is positive since each used column contributes twice its positive pair entry. This contradicts local maximality.

For a component on row set $I$ and $b$ columns we have $|\sum_{i\in I}X_i-bT|<24Q\epsilon<T/10$. For a nonempty proper subset of rows the unperturbed sum differs from every multiple of $T$ by at least $T/5$. The perturbation is below $T/10$ since $50\max_i|\delta_i|<T$. Thus every component contains all $r$ rows. The graph is a tree with $w+r-1$ edges.

The sum of the column degrees minus one per column is $r-1$, so at least $w-r+1$ columns are leaves. A row cannot meet $q_i+1$ leaf columns because $(q_i+1)T-X_i>T/10$ exceeds the possible combined margin error in units of $1/Q$. As $\sum_i q_i=w-r+1$, each row has exactly its quota and the other $r-1$ columns have degree two. Contracting these columns into row pairs gives a tree on the $r$ rows. No two pairs can coincide.

### Counting candidates and solving their faces

The routine `trees` enumerates all sets of $r-1$ distinct row pairs that connect all rows to row zero, orienting each tree away from zero. The enumeration finds 16 trees for four rows and 125 for five. For every edge choose a distinct labeled column containing its two rows. The other $w-r+1$ columns must be assigned to single rows. For their set $S$ and remaining quotas $v$, the number of assignments is

$$P(S,v)=\sum_{i\text{ allowed in }c,\ v_i>0} P(S\setminus\{c\},v-e_i),\qquad c=\max S.$$

Use $P(\varnothing,v)=[v=0]$. The routine `leaves` caches this recurrence using a bit mask for $S$. A support determines its tree, its $r-1$ column choices and its singleton assignment uniquely. Thus the count includes no multiplicity for reordering repeated singleton choices.

Repeated masks give identical columns up to relabeling. For each edge in order, the program chooses a mask and takes the first unused column of that type. It multiplies by the number of unused copies just before taking it. The product counts all distinct labeled placements for that pattern. Permuting copies bijects the remaining singleton assignments and preserves every gap. The count of singleton assignments itself always uses labeled columns.

For any such assignment construct $y$ in units of $1/Q$. Each leaf has mass $T$ in these units. Start each row's remaining demand at $X_i-q_iT$. Process tree edges in reverse order. On the column for parent $a$ and child $b$ put the child's remaining demand $z$ on $b$ and $T-z$ on $a$, subtracting the latter from the parent's demand. The routine `options` checks $T/10<z<T-T/10$ and zero residual demand at the root. These amounts are independent of the singleton assignment. The positive candidate count thus also proves the existence used above.

On a tree, deleting an edge separates two components. In either one the sum of row margins minus the sum of column margins equals the edge mass up to sign, since internal edges cancel. For any vector $v$ supported on the tree, let $s$ be the Euclidean norm of its combined margin vector. The cut formula bounds each of its at most 23 nonzero entries in absolute value by $24s$, since the tree has at most 24 vertices. Thus $|v^TDv|\le 2T(23\cdot24)^2 s^2$. If $v\ne0$ then $s>0$. Since $M>2T(23\cdot24)^2$, the objective is strictly concave on the face.

The maximum on this closed face exists and is unique. Applying the derivative estimate there and using the same cut identity, each entry differs from $y$ by less than $24\epsilon<T/(10Q)$. All active entries are therefore positive. Denote this stationary distribution by $x$. It remains to test the inactive cells.

### Exact gap test shared by many supports

For a distribution $p$ define

$$g_{ci}(p)=T L_{ci}-Q\sum_j D_{cij}p_{cj}.$$

This is $Q$ times the residual payoff from $F$ (half its gradient). Up to an additive constant independent of the cell, the corresponding payoff for the full objective is

$$g_{ci}(p)-QM(R_i(p)-R_i^*)-QM(C_c(p)-C_c^*).$$

For an edge $a\to b$ assigned to column $c$, set $u_0(p)=0$ at the root and recursively put

$$u_b(p)-u_a(p)=g_{cb}(p)-g_{ca}(p).$$

At $p=x$ the active payoffs agree, so $u_i(x)$ equals $QM(R_i(x)-R_i^*)$ up to a common additive constant. With active row $a$ and inactive row $i$ in the same column the true scaled payoff gap is therefore

$$g_{ca}(x)-g_{ci}(x)+u_i(x)-u_a(x).$$

The verifier evaluates this expression at $y$ instead. Each column has at most two positive entries. Replacing $x$ by $y$ changes any $g$ by less than $4TQ\cdot24\epsilon$. The potential difference uses the path between the rows, of length at most four. Including the local difference gives at most ten terms, so the total gap error is strictly below $10\cdot4TQ\cdot24\epsilon<T$. This comparison is checked with integers.

For a singleton column with active row $a$ the local difference at $y$ is $T(L_{ca}-L_{ci}+D_{cia})$. The program takes the minimum over all such choices, then subtracts the range of $u(y)$. This lower bound exceeds $T$ for every placement with completions. In the $r-1$ paired columns it computes the minimum gap directly. This minimum is either greater than $T$ or less than $-T$ for every feasible placement. A negative result excludes every completion by a positive inward derivative. A positive result certifies all completions by strict inactive gaps and strict concavity on the active face. Indeed any feasible direction moving outside the face then has negative first derivative, and every nonzero face direction has negative quadratic coefficient.

The counts by sorted row degrees include all labeled singleton assignments. As a separate cross-check, decoding Prüfer words, computing the edge masses from tree cuts and enumerating labeled placements of paired columns directly reproduced all five rows of candidate and accepted counts.

| Degrees | Block size | Candidates | ESSs |
| --- | ---: | ---: | ---: |
| 1, 1, 1, 3 | 28 | 20,160 | 20,160 |
| 1, 1, 2, 2 | 28 | 60,480 | 60,480 |
| Total | 28 | 80,640 | 80,640 |
| 1, 1, 1, 1, 4 | 57 | 320,045,760 | 320,045,760 |
| 1, 1, 1, 2, 3 | 57 | 4,883,094,048 | 4,743,996,128 |
| 1, 1, 2, 2, 2 | 57 | 5,425,826,880 | 4,991,463,184 |
| Total | 57 | 10,628,966,688 | 10,055,505,072 |

For the complete block each tree gives $7!$ choices by assigning columns bijectively to its three edges and four singleton rows. This also gives $16\cdot7!=80640$.

### Additional representative checks

Sort the degrees of the row tree. The verifier solves one accepted face for each of the two profiles in the complete block and three in the restricted block. These checks supplement the uniform gap proof. They require no symmetry between columns with different masks.

For each such support choose its last index $b$ and let $E$ have columns $e_i-e_b$ for the other active indices. The stationary point $x=e_b+Eu$ satisfies

$$Su=E^THe_b,\qquad S=-E^THE.$$

Bareiss elimination on the augmented matrix gives the successive leading minors of $S$ as pivots by the bordered minor identity. Symmetry permits updating only the upper triangle and the right hand side. Every division checks its remainder. Positive pivots verify positive definiteness by Sylvester's criterion. Back substitution recovers $(\det S)x$ in integers. The program checks the sum, exact positive support, equality of active payoffs and strict inequalities at all inactive entries of the actual block.

### Combining the blocks

For normalized distributions $x,y$ in the respective blocks write their values as $-a,-b$, so $a,b>0$. A point $(t x,(1-t)y)$ has value

$$-at^2-b(1-t)^2=-\frac{ab}{a+b}-(a+b)\left(t-\frac{b}{a+b}\right)^2.$$

Neither endpoint can maximize locally, even if the absent distribution is chosen arbitrarily. In the interior the normalized distributions and the split vary continuously with the point. At a strict local maximum each normalized distribution must maximize strictly in its own block by varying it alone. The split must also equal $b/(a+b)$. Conversely, near a pair of strict maxima, changing either distribution strictly decreases its block value, with positive coefficient for every interior split. With both distributions fixed, any change from the optimal split strictly decreases the value. This proves a bijection.

Apply this argument twice. The verifier checks entrywise negativity inside each block. Combining the two small blocks gives a strictly negative objective on their joint simplex, so they can in turn be combined with the large block. The copies occupy disjoint labeled coordinates, and the resulting exact count for $A$ is

$$80640^2\cdot10055505072=65389034915050291200.$$

For a direct check the verifier assembles all $113^2$ entries of $A$. For each representative, divide its integer stationary vector and the absolute value of its active payoff by their common divisor. Let $x,y,z$ be the three resulting vectors with active payoffs $-u,-v,-w$, respectively. The combined vector $(vwx,uwy,uvz)$ has active payoff $-uvw$. Dividing by the total mass normalizes the vector and scales all payoffs equally. For all $2\cdot2\cdot3=12$ triples the verifier checks the $10+10+23=43$ positive coordinates, exact active equality and strict inactive inequalities on $A$. Curvature follows from the individual block checks and the optimal mass splits.

## Geometry for the upper bound

Now $A$ is arbitrary and symmetric. Write $Q(v)=v^TAv$. On the support face of a strict local maximum the first derivative in every tangent direction is zero and $Q$ is negative definite on that tangent space. Otherwise there is a flat or upward curving line. Strict concavity on the face precludes any other local maximum there, even on its boundary. Thus supports are unique and incomparable. For distinct maxima $x,y$ we also have $Q(y-x)>0$, since a quadratic with strict local maxima at both ends of a segment must curve upward.

Use the complements of supports as members of an antichain. A link at $P$ keeps members containing $P$ and removes $P$ from each. The points are still strict maxima on the simplex with the coordinates of $P$ fixed to zero. Taking subfamilies is always allowed. Restricting the available vertices for missing sets does not require any more coordinates to be fixed to zero.

### Ordering and separation

Call a family ordered if the points can be ordered so every nonempty positive combination of forward displacements has positive $Q$. This property passes to subfamilies and links since the same displacements are used. A singleton member makes the family ordered. Indeed, if there is another point, $Q$ on the sum-zero space has a positive direction and is negative definite on the codimension-one subspace tangent to that singleton's facet. Completing the square gives coordinates $Q=s^2-\|u\|^2$. Use a common origin and order by $s$. For every forward difference $s>\|u\|$, a condition preserved by positive combinations. Families of size at most one need no comparison.

Fix an interior point $y$ in the order, with missing set $S$. Every other point $x$ has positive total mass on $S$ by incomparability. Restrict $x-y$ to $S$ and divide by that mass to get a probability vector. The convex hull of the earlier vectors is disjoint from that of the later vectors. Otherwise subtract the earlier convex combination of the full normalized displacements from the later one. The result has positive $Q$ by the order, yet vanishes on $S$ and is tangent at $y$.

Strictly separate the two compact convex hulls, for example by the perpendicular bisector of a shortest segment joining them. Since the vectors have sum one, absorb the threshold into the linear functional. It is positive on earlier vectors and negative on later ones. Partition $S$ into $B,C$ by putting positive coefficients in $B$, negative coefficients in $C$ and assigning zeros arbitrarily. Both parts are nonempty. No earlier member contains $B$ and no later member contains $C$. At the first point take $B$ empty, $C=S$, and at the last take the reverse, using incomparability.

In particular singletons must be endpoints. Every link has at most two singleton members, so linking at one vertex shows the graph of pair members has maximum degree two. An interior pair has one vertex entering, absent from all earlier members, and one leaving, absent from all later members. If there is a singleton, reverse the order if necessary to put it first. The earliest edge of a hypothetical cycle is interior because a singleton precedes it and the rest of the cycle follows it. The other cycle edge at its leaving vertex would then occur later, a contradiction. Thus the pair graph is a forest in that case.

## Counting by weight

Put $N=113$. At depth $p=|P|$ assign each residual member of size $s$ the integer weight

$$W(p,s)=\frac{N!\,s!}{(p+s)!},\qquad 1\le s<N-p.$$

Initially every member has weight $N!$. For $s\ge2$ the identity $sW(p+1,s-1)=W(p,s)$ counts its weight by summing over all its vertex links.

The tables count members of size at least two on $m$ available vertices. For a fixed pair count $e$ we bound their total weight. The ordered table returns all such bounds indexed by $e$, and the general table returns their maximum, using the reduced weights at depths 52 through 58 defined below. Only realizable cases need to be covered. For $m<2$ or $p\ge N-2$ the weight is zero. Otherwise we include $eW(p,2)$ directly. All recursive links increase $p$ and decrease $m$.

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

The routine `occurrences` caches this bound by depth, vertex count and exchange count. The ordered table also applies a vertex bound. At a vertex of pair degree $g$, the link of larger members avoids the $g$ neighbors. The incident pairs supply $g$ singleton witnesses. The order passes down even if $g=0$, so the score is the maximum entry of `ordered(p+1,m-1-g,g)`. Sum these scores by the degree calculation below, using the vertex bound outside $47\le p\le62$. Within that range the code uses the occurrence bound alone.

### Retaining forbidden edges across several links

The routine `general(p,f)` counts weight on all $m=N-p$ remaining vertices. Besides the graph $G$ of actual pairs, keep a simple graph $F$ of $f$ forbidden pairs. It has two properties.

1. No current member contains an edge of $F$.
2. The link at either endpoint of each edge of $F$ is ordered.

Initially $F$ is empty. We discard it outside depths 52 through 59, which only weakens the requirements. The graphs are disjoint, so $e=|G|\le\min(m,\binom m2-f)$. For $m=3$ only pairs can contribute. Otherwise, for each vertex $v$ let $g,j$ be its degrees in $G,F$, respectively. To bound the contribution from larger members take their link at $v$.

* If $g>0$, the incident pairs become singleton witnesses. If $g=0$ and $j>0$, the second property of $F$ supplies the order. In both cases the larger members in this link avoid all $g+j$ neighbors by incomparability or the first property. Use the maximum of `ordered(p+1,m-1-g-j,g)` after the adjustment below. No forbidden edges need to be passed to this ordered calculation.
* If $g=j=0$, use the general child bound, called `free` in the code. All edges of $G\cup F$ survive the link. The old prohibitions still hold and incomparability forbids every actual pair in a larger member. Each endpoint of an edge of $G$ had an ordered link because that link included a singleton. For an endpoint of an edge of $F$ we already had an ordered link. Linking there and at $v$ commutes, and an order passes to subfamilies and links. This proves the second property for the whole union.

At depths 51 through 57 pass just $G$ to the free child, using `general(p+1,e)`. At depth 58 pass $G\cup F$ using `general(p+1,e+f)`. Elsewhere the child discards the graph. Use $J=0$ when $f=0$. For $f>0$ use $J=2$ at depths 52 through 58 and $J=4$ at depth 59, since each retained pair graph has maximum degree two. The code sets `width` to $J+1$. Allowing $j>f$ in the local maximizations only enlarges their domains.

### Transferring weight between two orders of linking

Write $A_p(e,t)$ for the outgoing numerator at depth $p$ with $e$ current pairs, where $t\ge3$ is the size **after** linking once. Use $\alpha_p(e,t)=A_p(e,t)/32$. In increasing order of depth from 51 to 57 the numerators are

$$6,\quad19,\quad46,\quad A_{54}(e,t),\quad31,\quad24,\quad15.$$

At depth 54 use 60 for $1\le e\le21$, 56 for $22\le e\le36$ and $t=3$, 48 for $37\le e\le46$ and $t=3$, and 32 otherwise. The function `boost` gives the value for $t=3$. At all other depths outside the displayed range the numerator is zero.

The target of `general(p,f)` counts pairs in full. For a member of size $s\ge3$, sum $W(p+1,s-1)$ over its vertices, multiplying a summand by $1-\alpha_{p-1}(f,s)$ when its vertex has positive forbidden degree. At the depths with incoming transfers the graph retained is exactly the previous pair graph. Some summands may be negative. The target never exceeds ordinary weight and is integral by the checked divisibility by 32.

Call a vertex free if $g=j=0$. At a free vertex use the child target. At the others, let $k$ be the number of pairs in the ordered child, $Z=W(p+1,2)$ and $x$ the ordinary weight there. For a constant outgoing numerator $A$ and incoming numerator $B$ (zero when $g=0$ and $j=0$, respectively), a sufficient score is the ceiling of

$$(1-B/32)x+(A/32)(x-kZ).$$

The second term compensates for discounts taken inside free children. For each member $S$ of size $s\ge4$ first linked at a free $v\in S$, each discounted occurrence at $u\in S$ requires $g_u>0$ here, since the child's forbidden graph is $G$. This discount equals $\alpha_p(e,s-1)W(p+2,s-2)$. Linking first at $u$ adds

$$\alpha_p(e,s-1) W(p+1,s-1)=(s-1)\alpha_p(e,s-1) W(p+2,s-2),$$

which covers every choice of $v$. It suffices to pay just the fraction of those $s-1$ choices that are free. Triples become pairs, which receive no child discount. These arguments apply separately to each size when rates vary.

For the unranked bound $R_{gj}(k)$ use the largest outgoing numerator at each depth and cap the incoming numerator at 32. In particular use 46 leaving depth 53 and 60 leaving depth 54. `TRANSFER` stores the capped values. This makes the expression nondecreasing in $x$ at fixed $k$, so we may insert the ordinary ordered bound and take one ceiling. The ranked bounds below retain more information.

If a free vertex has a known ordered link, we may also use its ordinary ordered bound since its incoming discount vanishes. If the current family itself is ordered, its ordinary ordered bound covers its target. This proves the induction step once the vertex scores are summed.

### Allocating vertex degrees

Write $B_{gj}$ for `free` if $g=j=0$ and for $\max_k R_{gj}(k)$ otherwise in the general calculation. In the ordered calculation use the original child scores. The degree calculation applies both here and in the ordered recursion with $f=J=0$.

If $u$ vertices have actual degree two then the numbers of vertices of degrees zero, one and two are $m-2e+u$, $2e-2u$ and $u$. We have $\max(0,2e-m)\le u\le e$. A nonempty forest has at least two leaves, reducing the upper endpoint to $e-1$. The same reduction applies to any simple graph with one or two edges.

For integers $r,d$ with $d>0$ put $H_g=\max_j(dB_{gj}-rj)$ over the allowed range $0\le j\le J$. Since the forbidden degrees sum to $2f$, the weight beyond pairs is bounded by

$$\left\lfloor\frac{(m-2e)H_0+2eH_1+u(H_0-2H_1+H_2)+2fr}{d}\right\rfloor.$$

Take the larger endpoint value in $u$. For $f>0$ the function `allocation` tries the three slopes $(B_{gJ}-B_{g0})/J$ for $r/d$ and takes the smallest bound. When $f=0$, only $j=0$ is possible and no slope is needed. Each choice is valid separately. The ordered table uses $f=0$ and the same degree calculation.

## A sign restriction on triples

The additional bound in `sharp` is used at depths 51 through 59 with $m=N-p$ and $e\ge3$. We work in the current simplex after linking, so a pair or triple means a residual missing set. Call vertices incident to the pair graph $G$ nonisolates. Only the counted members are needed here.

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

Use $r_v$ for the cap on nonexceptional triples, $k_v$ for the total number of triples through a nonisolate $v$, and $D$ for the number of isolates with positive diagonal. Attribute every exceptional triple to one vertex at which it is an endpoint. At depths 53 through 57 count a triple attributed to a leaf twice, at each of its nonisolates. All other exceptional triples count once there. Let $d_v$ be this weighted count through $v$. Put $\lambda=6$ at these five depths and $\lambda=3$ elsewhere. Then

$$k_v\le r_v+d_v,\qquad\sum_{v\text{ nonisolated}} d_v\le\lambda a+4D.$$

A leaf can account for one triple with at most three nonisolates. A positive-diagonal isolate accounts for at most two triples, each with at most two nonisolates. Doubling the leaf contribution lets us recognize equality cases where all exceptional triples at a vertex include an isolate.

Put $Z=W(p+1,2)$. With no leaves take $t=\lfloor11Z/10\rfloor$ at depth 54 and $t=\lfloor9Z/10\rfloor$ elsewhere. With leaves take $t=\lfloor8Z/10\rfloor$. For $f=0$ use $w=0$. Otherwise try prices $w=\lfloor iZ/20\rfloor$ for the positive indices listed in `sharp`. Each choice bounds the same quantity by charging $t$ per exceptional incidence and $w$ per forbidden degree, as detailed below.

### Limiting the compensation by exchanges

At a nonisolate $u$ with $g=1$ or $2$, write $r=r_u$, $k=k_u$, and let $d$ be its weighted exceptional count. The rank argument supplies a set of at most $r+1$ vertices containing every possible nonexceptional partner and **all isolates**. This holds even when the partner count is zero, since the cap was truncated at zero. In particular the set contains every free vertex. Keep the entire set for this argument, even if some isolates are unavailable in the child.

At least $k-d$ nonexceptional triples yield pair members of that ordered link. The $g$ singleton witnesses occupy endpoints, so at least $k-d+g-2$ of these pairs are interior. Select all such interior pairs for exchanges. Each lies entirely in the partner set. Every child member of size at least three can contain at most

$$r+1-(k-d+g-2)=r+d+3-g-k$$

vertices from that set. Indeed, within the set omit the entering vertices initially and replace each leaving vertex by its entering vertex in order. The same argument as for the ordered table works with only these selected pairs. At every position the intersection with the partner set must fit the current slots. This also covers a negative lower bound on the number of exchanges.

Write $R=r+d$. We have $k\le R$ by the forest bound. For a parent member of size $s\ge4$ the fraction of its $s-1$ other vertices that are free is at most

$$\eta_g(R,k)=\min(3,c,R+3-g-k)/3.$$

Here $c=m-e-a/2$ counts all isolates, including all free vertices. Consequently in the adjusted score we may multiply the compensation term by $\eta_g(R,k)$ before taking the ceiling. This pays for all the free choices in the two-link calculation. The additional estimates below bound the same term. We allow $R$ to stop at $m+2$. Since $k\le m-1-g$, at $R=m+2$ we have $R+3-g-k\ge6$ and only the global isolate count is used below. If this truncation is used, $R-r\le d$ still holds.

### Pricing sides by their numbers of isolates

Fix the ordered child at a nonisolate $u$ of the parent pair graph. Write $Y=x-kZ$ for its weight beyond pairs, first using actual weight for $x$. A child member $T$ of size $s\ge3$ with $r$ parent isolates requires compensation at most $\alpha_p(r/s)W(p+1,s)$. Indeed only free vertices can induce a discount in the opposite order, and a particular choice costs $\alpha_p W(p+2,s-1)$. Let $B_*$ be six times the weight to be compensated before multiplication by $\alpha_p$. For $B_*$ we count all isolates in the fractions, including any that are unavailable as free vertices. The exchange bound gives $B_*\le 6\eta_g(R,k)Y$.

We can also count the compensation one isolate at a time. Put $m=N-p$. In the ordered link at $u$ there are at most $m-1-g-j$ available vertices. For a particular parent isolate $v$ still available, take just the members of size at least three containing $v$, then remove $v$. The resulting family is ordered by inheritance, has sizes at least two and uses at most $m-2-g-j$ vertices. Its ordinary weight is exactly the sum of $W(p+1,s)/s=W(p+2,s-1)$ over these members before removal. We may omit all singleton witnesses. An unavailable isolate contributes zero. Thus

$$B_*\le 6c\max\big(\texttt{ordered}(p+2,m-2-g-j,0)\big).$$

The two possible orders of linking need no extra multiplicity here. Each occurrence is indexed by the choice of $v$ and the child member that contains it.

### Counting isolate subsets during exchanges

For a third bound let $L=\min(c,R+3-g-k)$. When $L=0$ no compensation is needed. We use the following calculation for $1\le L\le5$. At depth 54 with $6\le c\le21$ the loose score also uses this calculation with the relaxed limit $L=c$. In the exchange argument the partner set includes every isolate. Thus at most $L$ isolates are present in the current set at any step. Each isolate is present over at most one interval of steps, since it enters at most once, leaves at most once and cannot reenter after leaving.

Use the universe of $M'=N-p-2$ vertices obtained by removing $u$ and one of its pair neighbors. All $c$ isolates remain. Every child member of size at least three lies in this universe by incomparability. Separate it into its first and last sides by the ordered argument. A side with $a'$ isolates and $b'$ others has type $(a',b')$. Each first side occurs for the first time as a subset here and each last side occurs for the last time. This includes an empty side at an endpoint. We use the same capacity $n(a',b')$ in either direction.

* If $a'=0$ use $\binom{M'-c}{b'}$.
* If $(a',b')=(1,0)$ use $L$. A singleton first side cannot have entered at a preceding selected pair, as the pair would contain it. Thus it was present initially. The reverse argument uses the final set.
* For the remaining types use

$$n(a',b')=\left(\binom L{a'}+(c-L)\binom{L-1}{a'-1}\right)\binom{M'-c}{b'}.$$

Indeed order the isolates by the start of their presence intervals, breaking ties arbitrarily. For a co-occurring subset, all earlier elements are present when the last one starts. Subsets drawn from the first $L$ isolates have the first binomial bound. Each later isolate is last for at most $\binom{L-1}{a'-1}$ choices. Allow arbitrary choices among the other vertices. This proves the displayed bound even if some isolates never occur in a member.

For each $d=2,3,4$ (only $4$ for $L\ge6$) pay $dY$ toward $B_*$, independently of the exceptional count denoted by $d$ earlier. For a member of size $s$ with $r$ isolates it remains to pay at most the positive part of $(6r/s-d)W(p+1,s)$. For two side types $(a',b'),(u',v')$ put $r=a'+u'$ and $s=r+b'+v'$. Whenever $r\le L$, $b'+v'\le M'-c$, $s\ge3$ and $6r>ds$, the routine `limited` constructs nonnegative prices satisfying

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

At depths 51 and 52 we use the loose limit 62 for $c>12$, using the slot fraction with no further isolate deductions. This is at least the number of available vertices. At depths 53 through 57 with $c\ge20$ (at least 31 for depth 54), the program uses a common bound for the compensation. The universe of $M'=N-p-2$ vertices contains at most $M'$ isolates and at most $M'-20$ other vertices. In `limited`, use $M'$ in place of $c$ for isolate capacities and independently use $M'-20$ in place of $M'-c$ for the other capacities and the enumeration of side types. Both changes enlarge the allowed counts. The slot bound when it is less than six stays unchanged because $c\ge20$. With one slot, replacing $c$ by $M'$ in $C=c(K-1)+h$ is also an upper bound. The program keeps the actual isolate count for the rank caps and for summing the vertex contributions.

### Two refinements of the ordered weight

We now detail how `adjusted` can lower the ordinary ordered estimate for $x$ before computing the compensation. Here $k$ counts pairs in the ordered child. Define

$$n=m-1-g-j,\qquad h=\max(0,k+g-2),\qquad K=n-h,\qquad w_s=W(p+1,s).$$

Select $h$ interior child pairs, including exceptional ones if needed. In these two refinements assume $K\ge4$. Use $s_0=\min(6,R+3-g-k)$ for the slot argument before taking the minimum with $c$. For a nonisolate of degree two in a graph without leaves, every exceptional triple through it has to be exceptional at an isolate. Such a triple adds at most one vertex outside the partner set. Consequently the union of endpoints of all $k$ pairs is contained in the partner set plus at most $d$ further vertices.

**Removing forbidden pairs.** For $c<20$ use this at depths 53 through 57 when $a=0$ or $a=2$. After excluding the $g+j$ neighbors, at least $e-2(g+j)$ edges of $G$ survive, since the linked vertex itself now has no incident edges. Incomparability excludes them from every large child member. Some may already be absent from the $D_2$ possibilities. Both endpoints of such an absent edge must participate in exchanges, because any nonparticipating vertex is present throughout, and every vertex is present at some step. At most $2h$ vertices participate, so at most $2h$ edges can be absent, by the maximum degree of two.

When $a=0$ and $s_0<6$ we have $R=r+d$ with no truncation. The pool of at most $r+1$ partners includes all $c$ isolates. By the observation about exceptional triples, at most $r+1-c+d=k+s_0+g-2-c$ participants can be nonisolates. Bound absent edges by the smaller of $2h$ and this number. The program floors the latter number at zero for formal ranks. Write $D$ for the resulting bound, using $2h$ alone otherwise.

This gives $L_0=\max(0,m-c-a/2-2(g+j)-D)$ forbidden pairs in the list of possibilities. This deduction and the earlier saving of $\lceil h/2\rceil$ unused pairs apply together. In that proof, uncharged pairs appearing in large members cannot be forbidden. Each unused group around a leaving or entering vertex has $K-1\ge3$ pairs, of which at most two are forbidden, so at least one other pair remains. The program checks that the ordered estimate equals the occurrence estimate including the pair weight. It can thus replace it by

$$\max(kZ+w_3,\ x-L_0 t_2),$$

where $t_2$ is the child pair price. The first term retains the case of at most one large member.

**One path of exchanges.** At depths 53 through 57 suppose $g=2$, $s_0=1$ and $c\le19$. Then $k=R=r+d$, so exactly $r$ triples are nonexceptional and there are no doubled exceptional incidences. Every exceptional triple through this vertex therefore includes an isolate. Each adds at most one vertex outside the partner set. The $k$ pairs thus lie on at most $k+1$ vertices, including all isolates in this pool. If $k>0$ a forest of maximum degree two on this many vertices with $k$ edges is a single path using every vertex in the pool. If $k=0$ there is at most one isolate, and we designate it as the path if available, or use any one available vertex when needed. Both endpoints of the order are occupied by singleton witnesses, so all pairs are interior. Exchanging along the path leaves room for just one path vertex at a time.

For the separate isolate link bound, this leaves only $n-k-1$ possible vertices after linking at an available isolate, since no other path vertex can occur with it in a large member. Thus $B_*\le6c\max(\texttt{ordered}(p+2,\max(0,n-k-1),0))$. We can use this even with the joint charges below. For the following independent bound on ordinary weight assume $K\ge4$ and omit the joint calculation.

Put $b'=2w_5\le w_4$. In doubled units assign price $2w_3$ to each singleton, $b'$ to each pair and an additional $2(w_4-b')$ to each pair entirely outside the path. Keep the original prices for subset sizes at least three. An empty or singleton side covers its member by singleton charges. A two plus two split uses at least one outside pair, and a two plus larger split pays at least $2w_5$. If both sides have size at least three, the original higher prices already cover the member. At each end of the large members we can deduct two singleton charges when there are at least two large members, since at least three are available and one suffices. Thus an independent upper bound for $x-kZ$ is

$$(2K-4)w_3 + b'D_2 +2(w_4-b')\binom{K-1}{2}+\sum_{i\ge3}t_iD_i.$$

This also covers a single large member since $K\ge4$. Use the smaller of the available bounds.

### Additional compensation bound at depths 53 through 56

Use the isolate limit $c\le28$ after the sharing rule, $K\ge3$ and $1\le\min(c,s_0)\le12$. Put $L=\min(c,s_0)$ if this minimum is less than six, and $L=c$ otherwise. Here we bound $20B_*$ directly. A child member of size $s\ge3$ containing $r$ isolates needs at most $120(r/s)w_s$. Use the first and last charges among large members, with singleton slots as before. The number of possible isolate pairs per direction is at most

$$I=\binom L2+(c-L)(L-1).$$

Indeed the presence intervals overlap at most $L$ at once. In order of starts, interval $i$ meets at most $\min(i-1,L-1)$ earlier intervals. More generally at most

$$J=\min(D_2,c(K-1)+Lh)$$

possible pairs meet at least one isolate. As in the one-isolate argument, use all $h'\ge h$ interior exchanges. At most $L$ isolates are present at any time by the partner pool bound. Each isolate present initially or entering later accounts for at most $n-h'-1$ pairs, and each entering nonisolate creates at most $L$ more. Substituting $h$ for $h'$ increases the estimate since $L\le c$. The original $D_i=\binom Ki+h\binom{K-1}{i-1}$ for $i\ge2$ still bound all possible subsets, as additional exchanges only remove possibilities.

Charge each singleton $S=40w_3-60w_4$ and each pair $b=24\min(L,5)w_5$. Raise the pair price to $30w_4$ when the pair meets an isolate and add another $40w_3$ when both are isolates. The verifier checks $S\ge120w_4$ and $30w_4\ge b$.

* A triple earns at least one singleton charge and all three pair charges. For $r=1$ at least two pair prices are raised. For $r=2$ one pair earns the extra $40w_3$, and for $r=3$ all three do. This covers $40rw_3$.
* For $s\ge4$ a singleton or empty side supplies at least $S$, enough by monotonicity of the weights. Two sides of size two collect at least $30w_4$ per isolate on their respective pairs. For $s\ge5$ a size-two side suffices by $r/s\le\min(L,5)/5$.
* With both sides of size at least three, the ordinary prices for subset sizes at least three already pay $2w_s$. Multiplication by $20\min(L,6)$ covers $120(r/s)w_s$ since $s\ge6$.

At the first and last large members at least three singleton slot charges are available in the corresponding direction and only one is necessary. We can therefore remove four such charges in total when there are at least two large members. With only one member, $2K-4\ge2$ still supplies a singleton charge, and all its pairs can be charged in one direction. It follows that

$$20B_*\le (2K-4)S+80Iw_3+2(D_2 b+J(30w_4-b))+20\min(L,6)\sum_{i\ge3}t_iD_i.$$

The routine `higher` computes the last sum before multiplication. Round the resulting bound for $B_*$ up after division by 20.

### Combining the transfer estimates

For the moment use $x=kZ+Y$ for the actual child weight and let $H$ be the smallest available upper bound for $B_*$ evaluated at the upper estimate for $Y$. The estimates are nondecreasing in $Y$. Use the separate isolate link bound for $1\le c\le12$ and the path variant where applicable. For constant numerators $A,B$, multiply the required score by 192 to get

$$6(32-B)(kZ+Y)+A B_*.$$

For $B\le32$ insert the upper estimates and round up after division. With unranked arguments 6 and 62 we need only $B_*\le6Y$.

At depth 54 the two intermediate outgoing rates have numerator 32 except on child triples. In that case use $32H+(A-32)H_4$ for the compensation numerator, where $A=\texttt{boost}(e)$ and

$$H_4=\min(H,\max(1,2K-4)\cdot2\min(3,c,s_0)w_3).$$

Indeed among just the large members of size three, each interior one uses a first or last singleton slot. The first and last use at least three each in their respective directions if distinct. The total is at most $2K$ slots, giving at most $2K-4$ triples in this case. With loose slot argument six one simply uses $\min(3,c)$ in the formula.

**Negative coefficients.** At depth 54 a nonisolate with $j>0$ has incoming numerator 46. Discard the negative contribution of $kZ$. Since $B_*\le6Y$, an upper bound for the remaining numerator is $\max(0,A-14)H$ using the largest outgoing rate over sizes. In the joint calculation below reserve 10 of the 14 units of negative weight for five-element members, so replace 14 by 4 here.

At depth 55 with $1\le f\le21$ and $j>0$ the incoming numerator is 60. Put $u=\min(3,c,s_0)$, or $\min(3,c)$ for loose slots. For each individual large child member with weight $y$ and isolate fraction $z$, put $b=6zy\le2uy$. For $u>0$,

$$\max(0,31b-6\cdot28y)\le\max(0,31-84/u)b.$$

For $u=0$ the positive part vanishes. Hence use $\lceil\max(0,31-84/u)H\rceil$ for the sum of positive parts when $u>0$. This leaves the negative parts available below. At $22\le f\le46$ the excess incoming rate applies only to child pairs. For $j>0$ use $31H$ beyond pairs. In all cases round the bound up after division by 192.

**Accounting for pairs with negative coefficient at depth 55.** Suppose $1\le f\le46$. Let $D'$ contain all vertices of positive forbidden degree, including isolates of $G$. Since $F$ has maximum degree two, $|D'|\ge f$. In `rate_key` we use a lower bound $d\le f$ in the same rate band, exact through 21 and rounded down to an even integer or the bottom of the band thereafter. Write $b=\texttt{boost}(d)-32$. Every vertex in $D'$ supplies a negative contribution $-bkZ/32$ for its child pairs. For isolates the unranked estimate capped the incoming rate at 32, so this saving is available there too.

At a nonisolate outside $D'$ the $k$ child pairs have at least $2\max(0,k-(m-d-1))$ endpoints in $D'$ counted with multiplicity, since the other vertices have degree at most two. Summing over these nonisolates counts at most twice the sum of child pair counts at vertices in $D'$. Indeed each parent triple containing one of those vertices can be counted from at most two other vertices. Thus we can omit all negative pair contributions at $D'$ and instead subtract

$$\max(0,k-(m-d-1))bZ/32$$

at each such nonisolate outside $D'$. The code rounds this deduction down. This is an aggregate bound, so the vertex scores must be used together for a given degree profile.

### Joint payment for five-element members

The following refinement applies at $c\le10$ in two cases. At depth 54 require $e\ge47$ and $f\le24$. At depth 55 require $0\le f\le21$. Here the ordinary part of the weight at nonisolates with $j=0$ is estimated jointly. The separate estimates for compensation still use the original bounds on $Y$. In the following argument $H,D,I$ denote subsets of a fixed parent five-set $S$, unrelated to the earlier scalar bounds. Let $H$ be its nonisolates with $j=0$, $D$ its nonisolates with $j>0$, and $I$ its isolates. Put $h_S=|H|$ and $n_S=|H|+|D|$. The required ordinary payment for these $H$ vertices is $2h_S w_4$ in doubled units. We can ignore $S$ if $h_S=0$.

#### Repricing a child at a vertex of $H$

Use $K,h,D_i,L_0$ from the ordinary bound at this vertex with $L_0=0$ if the forbidden deduction was omitted. When $K<4$ no such five-set occurs. Otherwise change the doubled-unit prices to

$$t'_2=\lceil5w_4/9\rceil-t_3,\qquad \Delta=t_2-t'_2,\qquad t'_1=t_1+3\Delta,$$

taking missing prices as zero and leaving higher prices unchanged. The program checks $\Delta\ge0$, $t'_2\ge2w_5$, $t'_1\ge10w_4$ and $2t'_1\ge E+3\Delta$. A child triple loses at most three pair prices and gains at least one increased singleton price. A member of size at least five with a side of size at most two is covered by a singleton or pair. Larger sides rely only on unchanged prices. Child four-sets will be covered jointly.

For at least two large child members we can still deduct $E+3\Delta$ in doubled units at each end. For a triple the three singleton and three pair charges in the end direction alone gain $6\Delta$ over the old prices, and the whole-set charge in the other direction remains available. For size at least four we have at least four singleton slots in the end direction, so we can spare two of them and still use one to cover even a whole parent five-set. With at most one large member the old allowance $w_3$ in ordinary units covers even $10w_4$ doubled units, since $w_3/w_4=(p+5)/4$.

Use all pair occurrences except forbidden pairs, giving back the exchange saving of $\lceil h/2\rceil t_2$. Increase a pair price by $7w_4/36$ when it meets an isolate and by another $25w_4/36$ when both are isolates. If $L=\min(c,s_0)<6$ use that limit, otherwise use $L=c$. The preceding interval arguments give capacities $J'=c(K-1)+Lh$ for pairs meeting isolates and $I'=\binom L2+(c-L)\max(0,L-1)$ for pairs of isolates. The change to the multiple-member bound in ordinary units is at most

$$(3K-3-D_2+L_0)\Delta+\lceil h/2\rceil t_2+
\left\lceil(7J'+25I')w_4/36\right\rceil.$$

This is the change in singleton and pair capacity less the change in end surplus, with the previous exchange saving restored. The program adds this to the original upper estimate (already maximized with the single-member case) and again allows $kZ+w_3$ by taking the larger value. This explains `shift` at $j=0$.

#### Occurrences available in several orders

The orders at nonisolates agree up to reversal when restricted to a common link. Indeed forward displacements belong to one positive cone in the space with that coordinate fixed. Any two such displacements have positive bilinear product in this space, and opposite ones have negative product, by the form $s^2-\|u\|^2$. The product on the intersection is intrinsic. Comparing with any fixed displacement determines every comparison up to the same reversal.

Call a subset $T\subset S$ containing a nonisolate a boundary subset if $S$ comes first or last among the members containing $T$, using any such nonisolate's order. At $v\in H$ a boundary pair containing $v$ gives a first or last singleton slot in the child. Indeed a preceding exchange entering that vertex, or a following one removing it in the reverse case, would itself contain the pair in the parent. The slot argument therefore applies. This singleton pays the entire $2h_S w_4$. Henceforth suppose there is no such pair.

A boundary triple containing $v\in H$ gives a first or last pair occurrence at that child. In the same direction each of its two three-element supersets inside the child four-set is also a first or last occurrence. For any $q\le4$ distinct pairs in four vertices their union of possible three-element supersets has cardinality at least $q$. Indeed each pair corresponds to a distinct edge on the four possible triples, and at most three edges can have all ends in three vertices. This argument applies separately by direction. Thus for up to four selected distinct pairs we obtain at least as many triple charges, in addition to the pair charges, without reuse. These occurrences are actual first or last occurrences so no other member uses them in that direction. For a triple $T$ the resulting fee, in units of $w_4/288$ of doubled weight, is at least

$$160+56|T\cap I|+200[|T\cap I|=2].$$

This uses $t'_2+t_3\ge5w_4/9$. The two-isolate increase is $56+200=256$ units in addition to the first 56. Let $C$ sum the largest four available fees (or all if fewer) at each $v\in H$.

For boundary pairs at vertices of $D$ count directed incidences from $D$ to $D$ and from $D$ to $I$ as $d_d,d_i$. At a fixed starting vertex there are at most $2K$ singleton slots for these endpoint incidences and at most $2c$ occurrences ending at isolates over all such five-sets, by first and last occurrence of each specific isolate. There is no need to count them if $K<4$. At depth 54 allow one ordinary $w_4$ per incidence of either kind, using the upper budget $(2K+2c)w_4$ per starting vertex. At depth 55 allow half an ordinary $w_4$ for the second kind only, with budget $cw_4$. These are the shifts at $j>0$.

At depth 54 each vertex in $D$ also contributes the reserved $10w_4/32$, or 180 fee units. At depth 55 the negative part available after compensation at such a vertex is at least $(28-31|I|/4)w_4/32$, or at least $504-140|I|$ fee units. Here $|I|\le3$ when both $H$ and $D$ are nonempty. This uses the positive-part bound above, so a negative contribution is never spent twice. The two inequalities checked by `five` are therefore

$$C+180|D|+576(d_d+d_i)\ge576h_S,$$
$$C+(504-140|I|)|D|+288d_i\ge576h_S.$$

#### Why the finite list in `five` suffices

Relabel $S$ so that $H,D,I$ are consecutive in this order. If $n_S<4$, use the separating partition in every nonisolate child. A split into two pairs makes both corresponding parent triples boundary triples. An empty side also allows any such split, since in that direction all subsets are new. A singleton side makes the corresponding parent pair a boundary pair, hence neither vertex can be in $H$. For a singleton pointing from $D$ to $D$ or $I$ mark all three triples containing the pair and add one to $d_d$ or $d_i$, respectively. The routine takes unions of marked triples, so a triple is counted only once per vertex.

For $n_S\ge4$ use the form $C_S=(B_{SS})^{-1}$ on the five lifted coordinate axes in $K^\perp$, as in the sign proof (here $K$ denotes the face tangent space). Label an axis 0 if its norm squared is nonpositive. Label positive axes 1 or 2 according to cone. To justify common labels, any three axes are in the hyperplane of a nonisolate outside the three, with one positive direction. Within it the signs of the bilinear products of positive axes distinguish equal and opposite cones. Fixing one positive axis as reference therefore gives consistent labels on every pair, by considering triples with the reference. If there is no positive axis all labels are zero.

Every parent triple $T\subset S$ contains a nonisolate. If $S$ is interior in the common order through $T$, there are earlier and later displacements which project to nonnegative coordinates on the two remaining axes. The projections are in opposite positive cones in the hyperplane at that nonisolate. The quadrant argument from the triple sign proof forces both axes to have positive norm squared and opposite labels. Thus mark $T$ whenever the two remaining labels are not 1 and 2 in some order. Likewise a pair involving a nonisolate must be boundary if the remaining three axes have the same nonzero label. Every nonzero nonnegative combination then lies in the same positive cone. The code skips a labeling if this gives a boundary pair at $H$, already covered by a singleton. Otherwise it uses the indicated directed counts at $D$. The enumeration includes all $3^5$ labelings before these skips. This completes the joint payment proof.

### Excluding a long path at depth 55

Suppose there are no leaves, $c\le10$, and $i$ is a degree-two vertex. We show that for

$$r=r_i>(m+5c-2)/2$$

the equality $k_i=r+d_i$ is impossible, where $d_i$ here is the exceptional incidence count. In that equality case the $r$ nonexceptional pairs in the link at $i$ form a single path on $r+1$ partners. Indeed they are a degree-at-most-two forest in a pool of at most $r+1$ vertices. We only need this nonexceptional path.

Work in $n_i^\perp$, with one positive direction. For each path vertex $j$ put $u_j=n_j-B_{ij}n_i$. On a path edge $jk$ their two-by-two Gram matrix is the Schur complement of $B_{ii}=1$ in $B_{\{i,j,k\}}$. Its inverse is the restriction of the inverse form to the axes $j,k$. By the quadrant argument in the link at $i$, this inverse has positive diagonals, negative off-diagonal and negative determinant. Inverting shows both vectors have strictly negative squared norm, and after setting $p_j=u_j/\sqrt{-Q(u_j)}$ we have

$$D(p_j,p_k)=-\cosh \ell_{jk},\qquad \ell_{jk}>0.$$

This holds for isolate partners too. We next prove for any two path vertices that $-D(p_j,p_k)$ is at least the hyperbolic cosine of the sum of lengths between them.

At an internal vertex $j$ with neighbors $b,d$, project $p_b,p_d$ orthogonally to $p_j^\perp$ within $n_i^\perp$. These projections have positive squared norms $\sinh^2\ell_{bj}$ and $\sinh^2\ell_{jd}$. They lie in opposite cones. Indeed the displacement from the maximum missing $i,j,b$ to the one missing $i,j,d$ has positive $Q$, is orthogonal to $n_i,p_j$, and has strictly positive $b$ coordinate and strictly negative $d$ coordinate. Its products with the two projections have these opposite signs.

Orient the path in traversal order. Consecutive differences $p_j-p_b$ and $p_d-p_j$ have positive squared norm $2(\cosh\ell-1)$ for the corresponding edge. Projecting them to $p_j^\perp$ keeps them positive and preserves their cones because the removed direction is negative. The projections are in the same cone by the preceding paragraph. Thus all forward differences, including their sums along subpaths, lie in one cone. For an earlier vertex $b$ and a later vertex $d$ separated by $j$, the projections of $p_b,p_d$ onto $p_j^\perp$ are therefore opposite. If the two subpaths have endpoint products $-\cosh u,-\cosh v$, their projections have norms $\sinh u,\sinh v$. In a space with one positive direction opposite positive vectors have product at most minus the product of their norms, by ordinary Cauchy-Schwarz in coordinates $s^2-\|x\|^2$. Adding the components along $p_j$ gives

$$D(p_b,p_d)\le-\cosh u\cosh v-\sinh u\sinh v=-\cosh(u+v).$$

Induction proves the claimed inequality.

For every nonisolate partner $j$, the triple proof gives $a_j=-B_{ij}>1$. Write $a_j=\coth t_j$ with $t_j>0$. For consecutive nonisolates $j,k$ the same proof gives $B_{jk}<-1$, hence

$$\cosh\ell_{jk}=\frac{a_ja_k-B_{jk}}{\sqrt{(a_j^2-1)(a_k^2-1)}}>\cosh(t_j+t_k).$$

Remove all vertices outside the path and all path neighbors of isolates. Any two remaining nonisolates either are consecutive or have a subpath starting and ending with edges between nonisolates. In the latter case its total length exceeds the sum of their two $t$ values. The product inequality and the same formula for the endpoint product give $B_{jk}<-1$ again. Thus no edge of $G$ remains, since a pair member needs a positive definite two-by-two Gram matrix. The deleted vertices number at most $m-r-1+2c$, each of degree at most two. This forces

$$m-c=e\le2(m-r-1+2c),$$

contradicting the displayed threshold. The square roots and hyperbolic functions describe only the geometric proof. The verifier uses the integer threshold.

### Maximizing over ranks

Write $R_{gj}(k,R)$ for the adjusted score at fixed pair count and rank allowance, including any redistribution of payments above. For each $R$ let $P_g(R)$ bound the maximum of $R_{gj}(k,R)+wj$ over allowed $j,k$ with $k\le R$. For fixed $g,j$, `by_degree` computes a bound `loose[k]` using slot argument 6 before limiting by the isolate count. This is valid for every rank. Indeed if the actual allowance exceeds six, the code uses only the unrestricted estimates in this case, except for restrictions following from the isolate count itself. If the actual allowance is smaller, relaxing it to six is safe. The deduction for forbidden pairs at argument six uses only the general $2h$ bound.

Start with prefix maxima of these loose scores, floored at zero. Without outgoing transfers this suffices. Otherwise let $C$ denote the isolate limit used by the code. Set $D=6$ for the no-leaf calculation at depths 53 through 57, and $D=\max(3,\min(C,6))$ otherwise. For $R+3-g-k\ge D$ retain the loose bound. For smaller allowances evaluate the rank-specific estimate as well, taking the minimum. Thus the prefix through $k=R+3-g-D$ is available immediately. Starting at $k=\max(0,R+4-g-D)$ only indices up to $R$ in the row need individual consideration. Skip a term if its loose bound is already covered. Processing $R$ in descending order preserves the shorter prefixes. Finally `ranked` takes the maximum over $j$ after adding $wj$.

The array for $g=1$ is unused when there are no leaves at depths 53 through 57. Negative rate keys at depth 55 encode the lower bound on $|D'|$ and are shared across $j>0$ inside each rate band. `by_degree` takes a running maximum with smaller indices to ensure monotonicity. The separate calculation with `omit=True` skips $k=R$ at degree two, which always has slot argument one. In this calculation too, retaining additional values from smaller indices is a safe enlargement.

Finally use

$$V_g(r)=\max_{r\le R\le m+2}\{P_g(R)-t(R-r)\}.$$

A backward sweep in `ranked` takes the maximum of $P_g(r)$ and $V_g(r+1)-t$ where the latter exists. For the actual vertex this bounds its required contribution plus $wj$ minus $td$. The sum of these exceptional incidence counts $d$ is at most $\lambda a+4D$ by the same endpoint count above, including exceptions at vertices whose total triple count is already within their cap.

For the long-path restriction, recompute the backward sweep on the suffix of ranks above the threshold using the array omitting equality. For such a rank, $k=R$ is impossible for every actual $R=r+d$ by the path proof. Truncation at $m+2$ cannot create this equality since $k<m$. Below the threshold keep the unrestricted calculation. Take running maxima once more so that the combined bound is nondecreasing. The monotonicity is used in the following optimizations.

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

At depths 53 through 57 for $2\le a\le e/2$, use the following estimate in place of the preceding leaf calculations. Put $P=e+a/2-h$. Use the baseline neighbor bound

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

On summing, the forbidden degrees contributed $2fw$. The subtractions at nonisolates are at most $t(\lambda a+4D)$, and the $D$ positive-diagonal isolates already supplied $4tD$. Hence the bound beyond pairs is

$$H+\lambda at+cI-2fw.$$

For each degree count take the minimum of the price bounds from `charge_at` and the coarse bound below. The code may stop trying prices once the value including pairs is at most the running maximum, since further minimization cannot change that maximum. Add the pair weight, maximize over degree counts and include the ordered case with at most one positive eigenvalue. The initial running maximum in `sharp` includes the best bound already obtained for earlier pair counts in `general`. Including this value cannot change the final maximum. The routine `sharp` can skip a degree count if the sum of pair weight and $a\max_j B_{1j}+b\max_j B_{2j}+c\max_j B_{0j}$ is already covered by its running maximum. This coarse bound allows every vertex its best forbidden degree independently.

Finally `general` takes the smaller of the original degree bound and this refinement for each eligible pair count, then the maximum over pair counts. It skips the refinement when the original bound is already covered by an earlier count. All calls to child links increase depth, and the same-depth ordered case uses only the separate ordered recursion.

The tables `FIRST` and `PREFERRED` only change the order of evaluation. The first suggests an initial edge count, checked in range, followed by every other count. The second moves an existing price to the front when present. No suggested value is used as a bound. The verifier fills the retained depths from deepest to shallowest and clears temporary caches to bound memory use.

## Root calculation

A full-support maximum is unique by strict concavity. Otherwise remove the $b$ singleton members and their vertices. All other members avoid those vertices by incomparability. Use `general(0)` for $b=0$ and the maximum entry of `ordered(0,113-b,b)` with the retained witnesses for $b=1,2$. Divide by $113!$, round down and add $b$.

| Singletons | Bound including singletons |
| --- | ---: |
| 0 | 42,576,430,225,224,186,366,214,660,684,618 |
| 1 | 12,553,385,074,943,281,039,309,140,693,901 |
| 2 | 7,324,164,770,421,469,282,541,068,747,863 |

Before rounding, the first case gives $3366627950196923026154351195695710678146996458466/79072574482826925$. The verifier checks this reduced fraction, the three integer bounds, the nearest rounding of the percentage and the strict comparison $200U_{113}<11\binom{113}{56}$ using the computed upper bound. The only first-order condition on inactive coordinates in the upper proof is a weak inequality.

## Credits

This proof and program adapt the order-110 certificate [#1064](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1064). The restricted grid data follow the 57-cell block used in #1061, building on #998. Nearby work includes orders 109 (#1065), 111 (#1072), 112 (#1066) and 114 (#1080). The work on orders 112 and 115 also informed the investigation of incidence prices. We thank the authors of these and earlier `max-number-of-ess` contributions.

The order-110 work adapts [#1061](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1061) for order 106. The related 54-cell block comes from the order-104 certificate [#1060](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1060), which improves the count for the grid of #993. Related certificates cover orders 103 (#1059), 105 (#1058), 107 (#1062) and 108 (#1063). The 28-cell block uses the complete grid of #53. The upper recursion follows the order-102 certificate [#1056](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1056), with the additional pair prices from #1054. The main predecessors also include the order-98 certificate #1052 and orders 94 (#1046), 100 (#1053) and 101 (#1055). The order-95 companion (#1049) supplies the additional exchange deductions, the negative-coefficient approach and the extension of saturation counting to several leaves. We also used the order-97 companion (#1048) for the calculation by forbidden degree. The exploratory work for orders 95 through 97 informed the comparison of isolate prices and exchange bounds. The order-91 certificate (#1038) developed the block calculation, sign argument, exchanges and link transfers. The order-93 calculation (#1044) supplied the pricing of pairs meeting an isolate when only one fits. Related results cover orders 92 (#1043), 90 (#1042), 89 (#1041), 88 (#1037), 87 (#1036), 86 (#1035), 85 (#1034) and 84 (#1033).

Another nearby result covers order 99 (#1050). The proof and program draw on the order-83 certificate [#1030](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1030), including its mass split, mask-dependent checks, ordered-family exchanges, forest bounds and transfer calculation. Related row and column calculations include #963, #993 and #1024. Related constructions include #983, #994 and #1019. Earlier upper calculations include #1018 and #1023. Nearby finite results include #1016, #1017, #1020, #1021, #1025, #1026, #1027, #1028 and #1029.

The upper argument builds on the order-69 proof and verifier [#1013](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1013). Related finite results include order 68 [#1012](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1012), order 67 [#1011](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1011) and order 66 [#1010](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1010). The upper calculation adapts the order-67 proof and code for the three transfers and the slot argument. Related calculations include order 65 [#1008](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1008), order 64 [#1007](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1007), order 63 [#1006](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1006) and the order-61 proof and verifier [#1002](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1002). Related finite certificates include order 62 [#1005](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1005), order 60 [#1001](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1001), order 59 [#1000](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1000), order 58 [#999](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/999), order 57 [#998](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/998) and order 56 [#995](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/995).

The proof and verifier also draw on the order-53 certificate [#990](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/990), the order-51 work [#988](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/988) and the order-50 certificate [#986](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/986). The two-link adjustment builds on order 54 [#993](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/993) and order 55 [#994](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/994). The order-52 certificate [#987](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/987) addresses order 52. The order-49 certificate [#985](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/985) uses five rows and payoff adjustments. Earlier finite certificates include order 47 [#982](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/982) and order 46 [#981](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/981).

The grid construction follows [jaykobdetar #53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53). The margin estimate, tree classification, face checks and ordered exchange use [#957](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/957). The separation, subset prices and joint degree method build on [#958](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/958) and [#960](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/960). The incomplete grids use [#962](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/962) and [#964](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/964). The sign restriction comes from [#963](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/963), the first and last large member calculation from [#967](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/967) and the degree split from [#968](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/968).

The proof and verifier adapt the order 38 certificate [#970](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/970), the row reward and exchange savings of [#969](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/969), and the cycle profiles of [#972](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/972). The order-40 proof and verifier [#973](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/973) are a basis of the upper bound, including inherited orders, accumulated forbidden edges and leaf assignments by rank. Order 41 is treated in [#974](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/974). The order-42 certificate is [#975](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/975). The order-44 proof and verifier appear in [#978](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/978). Neighboring orders 43 and 45 appear in [#977](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/977) and [#980](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/980).

The proof builds on the grid and joint degree work in [#954](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/954) and [#953](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/953), the singleton forest argument in [#919](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/919), and the earlier link bounds in [#914](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/914). The finite series includes #879 for geometric exclusions, #881 for forbidden pairs, #883 for surviving edges, #888 for degree allocation and refinements in #889, #891, #893, #896, #899, #903, #905, #907, #909 and #911. Other finite constructions include #183, #272, #684 and #932. Related growth work includes [#996](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/996), #350, #380, #420, #445, #462, #483, #572, #592, #605, #613, #627, #637, #693, #736 and [#952](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/952).

## Replay

Run `python -I run.py` using Python 3.12. Only the standard library and the verifier itself are needed. Both optimization modes `-O` and `-OO` exit with status 1 because the checks require assertions. The single output line is

    {"interval": ["65389034915050291200", "42576430225224186366214660684618"]}
