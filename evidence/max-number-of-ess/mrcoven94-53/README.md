# Finite ESS bounds for 51 strategies

For the [maximum ESS problem](https://lefttosolve.com/biology/p/max-number-of-ess), let $U_{51}$ denote the maximum number of evolutionarily stable strategies of a symmetric rational payoff matrix of order 51. We prove

$$871{,}548{,}440\le U_{51}\le 31{,}735{,}506{,}741{,}202.$$

The integer matrix below has exactly **871,548,440 ESSs**. The program checks $871{,}548{,}440^{24}>15{,}120^{51}$. The upper bound is **87.201 percent below** $\binom{51}{25}=247{,}959{,}266{,}474{,}052$ rounded to three decimal places. It applies to every real symmetric payoff matrix, including those with inactive payoff ties. The exact optimum remains open.

The construction uses five rows, seventeen columns and small adjustments to the row targets and the payoffs within columns. The calculation separates the 927,645,576 possible supports by the placement of four columns of degree two. All completions with the same placement can be tested together. For the upper bound we strengthen the count of unused pairs at exchanges and apply the triple sign restriction at depths 22 through 26.

For clarity, the equivalence with ESS holds even for inactive ties. For every feasible unit direction $v$ at $x$, expand the payoff change as $2t v^TAx+t^2 v^TAv$. Strict local maximality requires $v^TAx\le0$, with $v^TAv<0$ whenever equality holds. These are exactly the two ESS tests against a mutant $x+tv$ by symmetry. Conversely the feasible unit directions form a compact set. On a neighborhood of the zero-linear-term directions the quadratic term is negative. On the remaining compact set the linear term is bounded strictly below zero and the quadratic term is bounded above. Thus the tests imply strict decrease for all sufficiently small positive distances, uniformly in direction. This argument also applies on every restricted simplex.

## The integer game

Index rows by $i=0,\ldots,4$ and columns by $c=0,\ldots,16$. The masks in column order are

$$7,7,11,11,19,19,13,13,21,21,25,14,14,22,22,26,28.$$

Keep $(c,i)$ when the mask has bit $2^i$ set, ordering the retained cells by $5c+i$. All seventeen columns have three cells. Put

$$T=10^9,\qquad Q=17T,\qquad M=10^{42},\qquad q=(3,3,3,2,2),$$
$$\delta=(540,620,-162,-1037,39),\qquad X_i=(q_i+1)T-T/5-\delta_i.$$

Use the integer table `DATA` in `run.py` as part of the explicit construction. For each mask the first tuple lists $L_{ci}$ in increasing retained row order. The second lists $D_{cij}-T$ for pairs $i<j$ of retained rows in lexicographic order. Set $D_{cji}=D_{cij}$ and $D_{cii}=0$. For example, mask 7 gives linear entries $(0,-2717,-147)$ and pair entries $(T+206397,T+207370,T+207515)$ for pairs $(0,1),(0,2),(1,2)$. With bracket notation for indicators the matrix is

$$A_{ci,bj}=\frac MT(X_i+X_j)+L_{ci}+L_{bj}-17M([c=b]+[i=j])-17[c=b]D_{cij},$$

where the last term is zero for different columns. The verifier constructs all 2,601 entries and checks integrality and symmetry. The table was selected by searching for positive inactive payoff gaps. Its selection method is unnecessary for verification.

Write $R,C$ for the row and column sums of a distribution $x$. Set $R^*=X/Q$ and $C^*_c=T/Q$. Let $D$ be the block diagonal matrix of the within-column entries. Since the coordinates sum to one,

$$\frac{x^TAx}{17}=F(x)-M\left(\|R-R^*\|^2+\|C-C^*\|^2\right)+\text{constant},\qquad
F(x)=2L^Tx/17-x^TDx.$$

### All possible supports

There exists a distribution $y$ on the retained cells with the target margins. Below we construct one on each candidate support. For the present argument just one suffices. At a local maximum the derivative towards $y$ is nonpositive, so

$$M\left(\|R-R^*\|^2+\|C-C^*\|^2\right)\le (x-y)^T(L/17-Dx)\le 6T.$$

The last step uses $\|x-y\|_1\le2$, $|L_{ci}|<T$ and $|D_{cij}|<2T$. Each margin error is therefore strictly less than $\epsilon=10^{-15}$. This reasoning works on any face containing its own balanced $y$.

In the bipartite graph whose edges are positive cells, all 22 vertices occur. A cycle would give a two-sided feasible direction alternating in sign along its edges, with no margin change. Its quadratic coefficient in $F$ is positive since each used column contributes twice its positive pair entry. This contradicts local maximality.

For a component on row set $I$ and $b$ columns we have $|\sum_{i\in I}X_i-bT|<22Q\epsilon<T/10$. For one to four rows the unperturbed sum differs from every multiple of $T$ by at least $T/5$. The perturbation is below $T/10$ since $50\max_i|\delta_i|<T$. Thus every component contains all five rows. The graph is a tree with 21 edges.

At least thirteen columns are leaves. A row cannot meet $q_i+1$ leaf columns because $(q_i+1)T-X_i>T/10$ exceeds the possible combined margin error in units of $1/Q$. As $\sum_i q_i=13$, each row has exactly its quota and the other four columns have degree two. Contracting these columns into row pairs gives a tree on the five rows. No two pairs can coincide.

### Counting candidates and solving their faces

The routine `trees` enumerates all four-edge subsets of the ten row pairs connected to row zero, orienting each tree away from zero. There are 125 trees. For every edge choose a distinct labeled column containing its two rows. The other thirteen columns must be assigned to single rows. For their set $S$ and remaining quotas $v$, the number of assignments is

$$P(S,v)=\sum_{i\text{ allowed in }c,\ v_i>0} P(S\setminus\{c\},v-e_i),\qquad c=\max S.$$

Use $P(\varnothing,v)=[v=0]$. The routine `leaves` caches this recurrence using a bit mask for $S$. A support determines its tree, its four column choices and its singleton assignment uniquely. Thus the count includes no multiplicity for reordering repeated singleton choices.

Repeated masks give identical columns up to relabeling. For each edge in order, the program chooses a mask and takes the first unused column of that type. It multiplies by the number of unused copies just before taking it. The product counts all distinct labeled placements for that pattern. Permuting copies bijects the remaining singleton assignments and preserves every gap. The count of singleton assignments itself always uses labeled columns.

For any such assignment construct $y$ in units of $1/Q$. Each leaf has mass $T$ in these units. Start each row's remaining demand at $X_i-q_iT$. Process tree edges in reverse order. On the column for parent $a$ and child $b$ put the child's remaining demand $z$ on $b$ and $T-z$ on $a$, subtracting the latter from the parent's demand. The routine `options` checks $T/10<z<T-T/10$ and zero residual demand at the root. These amounts are independent of the singleton assignment. The positive candidate count thus also proves the existence used above.

On a tree, deleting an edge separates two components. In either one the sum of row margins minus the sum of column margins equals the edge mass up to sign, since internal edges cancel. Hence for any vector $v$ supported on the tree each entry is bounded in absolute value by 22 times the Euclidean norm $s$ of its combined margin vector. Thus $|v^TDv|\le 2T(21\cdot22)^2 s^2$. If $v\ne0$ then $s>0$. Since $M>2T(21\cdot22)^2$, the objective is strictly concave on the face.

The maximum on this closed face exists and is unique. Applying the derivative estimate there and using the same cut identity, each entry differs from $y$ by less than $22\epsilon<T/(10Q)$. All active entries are therefore positive. Denote this stationary distribution by $x$. It remains to test the inactive cells.

### Exact gap test shared by many supports

For a distribution $p$ define

$$g_{ci}(p)=T L_{ci}-Q\sum_j D_{cij}p_{cj}.$$

This is $Q$ times the residual payoff from $F$ (half its gradient). Up to an additive constant independent of the cell, the corresponding payoff for the full objective is

$$g_{ci}(p)-QM(R_i(p)-R_i^*)-QM(C_c(p)-C_c^*).$$

For an edge $a\to b$ assigned to column $c$, set $u_0(p)=0$ at the root and recursively put

$$u_b(p)-u_a(p)=g_{cb}(p)-g_{ca}(p).$$

At $p=x$ the active payoffs agree, so $u_i(x)$ equals $QM(R_i(x)-R_i^*)$ up to a common additive constant. With active row $a$ and inactive row $i$ in the same column the true scaled payoff gap is therefore

$$g_{ca}(x)-g_{ci}(x)+u_i(x)-u_a(x).$$

The verifier evaluates this expression at $y$ instead. Each column has at most two positive entries. Replacing $x$ by $y$ changes any $g$ by less than $4TQ\cdot22\epsilon$. The potential difference uses the path between the rows, of length at most four. Including the local difference gives at most ten terms, so the total gap error is strictly below $10\cdot4TQ\cdot22\epsilon<T$. This comparison is checked with integers.

For a singleton column with active row $a$ the local difference at $y$ is $T(L_{ca}-L_{ci}+D_{cia})$. The program takes the minimum over all such choices, then subtracts the range of $u(y)$. This lower bound exceeds $T$ for every placement with completions. In the four paired columns it computes the minimum gap directly. This minimum is either greater than $T$ or less than $-T$ for every feasible placement. A negative result excludes every completion by a positive inward derivative. A positive result certifies all completions by strict inactive gaps and strict concavity on the active face. Indeed any feasible direction moving outside the face then has negative first derivative, and every nonzero face direction has negative quadratic coefficient.

The following counts separate the tree shapes. A separate calculation using Prüfer words, edge cuts for the balanced masses and forward polynomial multiplication for the singleton counts reproduced both totals.

| Sorted row degrees | Candidate supports | Certified ESSs |
| --- | ---: | ---: |
| 1, 1, 1, 1, 4 | 30,041,064 | 30,041,064 |
| 1, 1, 1, 2, 3 | 430,949,184 | 413,835,200 |
| 1, 1, 2, 2, 2 | 466,655,328 | 427,672,176 |
| All | 927,645,576 | 871,548,440 |

### Additional representative checks

The verifier also solves one accepted face for each of the nine degree profiles obtained by sorting the degrees separately within rows of quota three and rows of quota two. These checks supplement the placement tests above. No symmetry between different column masks is assumed.

For each such support choose its last index $b$ and let $E$ have columns $e_i-e_b$ for the other active indices. The stationary point $x=e_b+Eu$ satisfies

$$Hu=E^TAe_b,\qquad H=-E^TAE.$$

Bareiss elimination on the augmented matrix gives the successive leading minors of $H$ as pivots by the bordered minor identity. Symmetry permits updating only the upper triangle and the right hand side. Every division checks its remainder. Positive pivots verify positive definiteness by Sylvester's criterion. Back substitution recovers $(\det H)x$ in integers. The program checks the sum, exact positive support, equality of active payoffs and strict inequalities at all inactive entries of the actual 51-strategy game.

## Geometry for the upper bound

Now $A$ is arbitrary and symmetric. Write $Q(v)=v^TAv$. On the support face of a strict local maximum the first derivative in every tangent direction is zero and $Q$ is negative definite on that tangent space. Otherwise there is a flat or upward curving line. Strict concavity on the face precludes any other local maximum there, even on its boundary. Thus supports are unique and incomparable. For distinct maxima $x,y$ we also have $Q(y-x)>0$, since a quadratic with strict local maxima at both ends of a segment must curve upward.

Use the complements of supports as members of an antichain. A link at $P$ keeps members containing $P$ and removes $P$ from each. The points are still strict maxima on the simplex with the coordinates of $P$ fixed to zero. Taking subfamilies is always allowed. Restricting the available vertices for missing sets does not require any more coordinates to be fixed to zero.

### Ordering and separation

Call a family ordered if the points can be ordered so every nonempty positive combination of forward displacements has positive $Q$. This property passes to subfamilies and links since the same displacements are used. A singleton member makes the family ordered. Indeed, if there is another point, $Q$ on the sum-zero space has a positive direction and is negative definite on the codimension-one subspace tangent to that singleton's facet. Completing the square gives coordinates $Q=s^2-\|u\|^2$. Use a common origin and order by $s$. For every forward difference $s>\|u\|$, a condition preserved by positive combinations. Families of size at most one need no comparison.

Fix an interior point $y$ in the order, with missing set $S$. Every other point $x$ has positive total mass on $S$ by incomparability. Restrict $x-y$ to $S$ and divide by that mass to get a probability vector. The convex hull of the earlier vectors is disjoint from that of the later vectors. Otherwise subtract the earlier convex combination of the full normalized displacements from the later one. The result has positive $Q$ by the order, yet vanishes on $S$ and is tangent at $y$.

Strictly separate the two compact convex hulls, for example by the perpendicular bisector of a shortest segment joining them. Since the vectors have sum one, absorb the threshold into the linear functional. It is positive on earlier vectors and negative on later ones. Partition $S$ into $B,C$ by putting positive coefficients in $B$, negative coefficients in $C$ and assigning zeros arbitrarily. Both parts are nonempty. No earlier member contains $B$ and no later member contains $C$. At the first point take $B$ empty, $C=S$, and at the last take the reverse, using incomparability.

In particular singletons must be endpoints. Every link has at most two singleton members, so linking at one vertex shows the graph of pair members has maximum degree two. An interior pair has one vertex entering, absent from all earlier members, and one leaving, absent from all later members. If there is a singleton, reverse the order if necessary to put it first. The earliest edge of a hypothetical cycle is interior because a singleton precedes it and the rest of the cycle follows it. The other cycle edge at its leaving vertex would then occur later, a contradiction. Thus the pair graph is a forest in that case.

## Counting by weight

Put $N=51$. At depth $p=|P|$ assign each residual member of size $s$ the integer weight

$$W(p,s)=\frac{N!\,s!}{(p+s)!},\qquad 1\le s<N-p.$$

Initially every member has weight $N!$. For $s\ge2$ the identity $sW(p+1,s-1)=W(p,s)$ counts its weight by summing over all its vertex links.

The tables count members of size at least two on $m$ available vertices. For a fixed pair count $e$ we bound their total weight. The ordered table returns all such bounds indexed by $e$, and the general table returns their maximum. Only realizable cases need to be covered. For $m<2$ or $p\ge N-2$ the weight is zero. Otherwise we include $eW(p,2)$ directly. All recursive links increase $p$ and decrease $m$.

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

### Charging the first and last large members

Call members of size at least three large. The first large member can use the full first-occurrence count for every subset size. The last large member can likewise use the full last-occurrence count. For $r\ge2$ we can simply record occurrences among large members only. The original first and last claims remain valid, and an entire large member occurs only once by incomparability.

For $r=1$ the budget is only $k$, so we need a separate argument. Give each of the $k$ initial vertices its own slot, and let the entering vertex inherit the slot of the leaving vertex at each selected exchange. Use first and last occurrences of slots among large members. A vertex claimed as first by separation cannot have entered at a preceding selected pair, since that pair would already contain it. Thus it is the original occupant of its slot, and this is the first large member using that slot. Reversing the exchanges proves the last claim. At the first large member all its slots are new, even if some have already changed occupants. At the last large member all its slots are used for the last time.

For the first large member of size $s$, this gives at least $U(s,0,r)$ charges for each $r$, including the last occurrence of the whole set when $r=s$. Reverse first and last at the other end. In doubled weight units the surplus at each end is therefore at least

$$E=\min_{3\le s\le L}\left(\sum_r t_r U(s,0,r)-2W(p,s)\right)\ge0.$$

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

### A second saving for five or more slots

We now show that for $k\ge5$ the saving per direction can be increased to

$$H=\max(h,2h-2(k-3)).$$

Use the same first charges as above. A pair with no charged first occurrence can pay one unit. We use it either when destroyed without ever occurring in a large member, when first occurring in a large member without a first charge, or at the end if still available and unseen. These uses are disjoint. Also allow one unit at each interior large member with a singleton side in the separation. There are at most $2(k-3)$ such members. Each consumes a first or last slot occurrence and the first and last large members already use at least three in their respective directions.

We account for two units per exchange. Before the first large member use two destroyed pairs at each exchange. Thereafter put a debt of two on each entering vertex. A vertex with outstanding debt is tracked in one of two states.

* A fresh vertex has appeared in no large member. There are at most three tracked fresh vertices, each owing one or two units, with at most one owing two.
* A veteran has appeared in exactly one large member, a triple, and owes half a unit. At most one partner from that triple can occur with it again in a large member. Two veterans appearing together at a new large member have never appeared together before.

All tracked vertices entered at selected exchanges, so none can be the singleton first side $B$. The states start empty immediately after the first large member. We discard vertices once paid.

At each further exchange pay off the leaving vertex if tracked and reduce each surviving fresh debt by one, except as specified below. A surviving fresh vertex gives an unseen pair with the leaving vertex. If the latter is fresh, all $k-1\ge4$ destroyed pairs are unseen and suffice for its own debt and the at most two other reductions. If it is a veteran, at least $k-3\ge2$ are unseen. With $d$ surviving fresh vertices at least $\max(d,2)$ are unseen. After paying the half unit, reduce the largest $\max(0,d-1)$ fresh debts by one, also reducing the sole debt if $d=1$. This leaves at most two one-unit debts. An untracked departure needs no payment of its own. We may now add the new two-unit debt, preserving the restrictions.

Here are the details at a large member of size $s$ after the first. Write $d,r$ for its tracked fresh and veteran counts, $n=d+r>0$. Their debt is at most

$$D=d+[d>0]+r/2.$$

Of the $\binom n2+n(s-n)$ pairs meeting them, at most $r$ have appeared before. Only a veteran with an untracked partner can repeat a pair. If $B$ is a singleton it is untracked and new, so the number of repeats is zero when it is the only untracked vertex. It is also zero when all vertices are tracked.

For an interior member, at most $n$ of these pairs are charged first if $|B|=1$, at most one if $|B|=2$, and none otherwise. At the last large member none is charged first. Subtract these bounds and the repeat bound from the displayed pair count. Add one unit for an interior singleton $B$ or for an interior triple with $|B|=2$. This lower bound on payment suffices except possibly for a residual debt on triples. The routine `check_exchange` checks these inequalities in half units for every size up to 51. It codes the last member by zero and groups all interior $|B|\ge3$ together. The residual never exceeds $\min(2,d)$ half units, and two half units with $|B|=2$ require $d=3$.

Clear all old veterans present. For each residual half unit make a different fresh vertex present into a veteran. With singleton $B$, these vertices are in the two-element $C$, which can never occur together again. With $|B|=2$, the singleton $C$ cannot occur again, so choose a vertex in $B$ for one half unit and the vertex in $C$ for a second if needed. When just half a unit remains, if the only fresh vertex lies in $C$, it too can be used. At the last member any choices work. Thus each new veteran can repeat with at most one former partner. Two created together cannot meet again, and veterans created at different times cannot have met before while both are still tracked, since each has only one previous appearance. This proves the state conditions inductively.

Finally let $d,r$ count all remaining fresh vertices and veterans. The unseen pairs meeting fresh vertices number $\binom d2+d(k-d)$. Among the other pairs at least

$$\max\left(0,\binom r2-\lfloor r/2\rfloor,\binom r2+r(k-d-r)-2r\right)$$

are unseen. Indeed the previously seen veteran pairs form a matching, and each veteran has seen only two partners in total. The code checks that these counts together pay $D$ for every allowed $k,d,r$. This finishes the accounting. Removing the at most $2(k-3)$ extra units gives the asserted saving, also valid in reverse. Replace $h t_2$ in the previous bound by $H t_2$.

For $k=L=4$ we additionally use $4W(p,3)+hW(p,4)$. There are at most four triples, since every interior triple consumes a singleton occurrence and at most two such occurrences remain after the endpoints. At most one quadruple is possible in each of the $h+1$ successive slot configurations. If there is any triple, its configuration cannot have a quadruple by incomparability. With no triple the one additional quadruple is covered by $W(p,3)$.

The ordered table also applies a vertex bound. At a vertex of pair degree $g$, the link of larger members avoids the $g$ neighbors. The incident pairs supply $g$ singleton witnesses. The order passes down even if $g=0$, so the score is the maximum entry of `ordered(p+1,m-1-g,g)`. Sum these scores by the degree calculation below, taking the smaller of this bound and the occurrence bound at depths $p\ge18$. At shallower depths we use just the vertex bound to save time.

### Retaining forbidden edges across several links

The routine `general(p,f)` counts weight on all $m=N-p$ remaining vertices. Besides the graph $G$ of actual pairs, keep a simple graph $F$ of $f$ forbidden pairs. It has two properties.

1. No current member contains an edge of $F$.
2. The link at either endpoint of each edge of $F$ is ordered.

Initially $F$ is empty. We discard it outside depths 23 through 26, which only weakens the requirements. The graphs are disjoint, so $e=|G|\le\min(m,\binom m2-f)$. For $m=3$ only pairs can contribute. Otherwise, for each vertex $v$ let $g,j$ be its degrees in $G,F$, respectively. To bound the contribution from larger members take their link at $v$.

* If $g>0$, the incident pairs become singleton witnesses. If $g=0$ and $j>0$, the second property of $F$ supplies the order. In both cases the larger members in this link avoid all $g+j$ neighbors by incomparability or the first property. Use the maximum of `ordered(p+1,m-1-g-j,g)`. No forbidden edges need to be passed to this ordered calculation.
* If $g=j=0$, use `general(p+1,e+f)`, called `free` in the code. All edges of $G\cup F$ survive. The old prohibitions still hold and incomparability forbids every actual pair in a larger member. Each endpoint of an edge of $G$ had an ordered link because that link included a singleton. For an endpoint of an edge of $F$ we already had an ordered link. Linking there and at $v$ commutes, and an order passes to subfamilies and links. This proves the second property for the whole union.

It follows inductively that $F$ at depth $p=23,24,25,26$ is a union of at most $p-22$ graphs of maximum degree two. Thus $j$ ranges from zero to $J=\min(f,\max(0,2(p-22)))$, inclusive, and `width` is $J+1$. Outside these depths $f=0$ after discarding. This argument uses all surviving edges together, even if several earlier graphs met at one vertex.

Write $B_{gj}$ for the child bounds just obtained. The degree calculation applies both here and in the ordered recursion with $f=J=0$.

If $u$ vertices have actual degree two then the numbers of vertices of degrees zero, one and two are $m-2e+u$, $2e-2u$ and $u$. We have $\max(0,2e-m)\le u\le e$. A nonempty forest has at least two leaves, reducing the upper endpoint to $e-1$. The same reduction applies to any simple graph with one or two edges.

For integers $r,d$ with $d>0$ put $H_g=\max_j(dB_{gj}-rj)$ over the allowed range $0\le j\le J$. Since the forbidden degrees sum to $2f$, the weight beyond pairs is bounded by

$$\left\lfloor\frac{(m-2e)H_0+2eH_1+u(H_0-2H_1+H_2)+2fr}{d}\right\rfloor.$$

Take the larger endpoint value in $u$. The function `allocation` tries zero and the slope between the two endpoints of each score row for $r/d$ and takes the smallest bound. Each choice is valid separately. The ordered table uses $f=0$ and the same degree calculation.

## A sign restriction on triples

The additional bound in `sharp` is used at depths 22 through 26 with $m=N-p$ and $e\ge3$. We work in the current simplex after linking, so a pair or triple means a residual missing set. Call vertices incident to the pair graph $G$ nonisolates. Only the counted members are needed here.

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

For any subset of $\{2,\ldots,h\}$ satisfying the exclusions, use $n_l=l$ on the subset and $n_l=l+1$ elsewhere. Discard patterns with a requirement exceeding $P$. In particular if $h=P$, saturation at $h$ is mandatory. The real saturation pattern occurs among the retained cases, with $D_l\ge n_l$. Every one of those $D_l$ neighbors has value greater than the absolute value of negative number $l$.

Apply the partner count and forest argument separately at each nonisolate. The resulting caps on nonexceptional triple counts are

$$r_l=m-2-n_l\quad\text{for negative rank }l,\qquad
r'_u=\max(0,c-1+|\{l:n_l<u\}|)\quad\text{for nonnegative rank }u.$$

Indeed the negative has at most $m-1-n_l$ partners. The nonnegative has at most $c+|\{l:n_l<u\}|$. The recurrence below optimizes over the patterns without listing them.

### Pricing the individual limits with and without leaves

Use $r_v$ for each nonisolate's cap on nonexceptional triples and $k_v$ for the total number of triples through it. Let $D$ be the number of isolates with positive diagonal. The exceptional triples imply

$$\sum_{v\text{ nonisolated}}\max(0,k_v-r_v)\le 3a+4D.$$

Indeed each leaf can account for one exceptional triple contributing at most three incidences. Each positive-diagonal isolate accounts for at most two, each with at most two nonisolated vertices. Degree-two vertices cannot have exceptional triples at their own endpoints.

Put $Z=W(p+1,2)$. Choose $t=Z$ when $a=0$ and $t=\lfloor 3Z/4\rfloor$ otherwise. For $f=0$ use $w=0$. Otherwise try $w=\lfloor iZ/20\rfloor$ for $i=10,11,12,13,14,15$. Any one choice works independently.

For $g=1,2$ and $0\le j\le J$, let $R_{gj}(k)$ denote entry $k$ of `ordered(p+1,m-1-g-j,g)`. Its index counts child pairs, exactly the triples at that vertex. The routine `ranked` computes

$$V_g(r)=\max_{j,k}\big(R_{gj}(k)+wj-t\max(0,k-r)\big)$$

over available indices. For each $k$ a maximum over $j$ is followed by a backward pass subtracting $t$ per step and a prefix maximum. The backward pass covers $k$ at or above the cap and the prefix maximum includes smaller $k$ at no penalty. With no leaves, `cycle_charge` maximizes $\sum_v V_2(r_v)$ over all permitted patterns. Fix $h$ and first use the baseline $n_l=l+1$ at every rank, even if a final saturation will be mandatory. The negative cap at $l$ is $m-3-l$, and the nonnegative cap at $u$ is

$$\max(0,c-1+\min(h,\max(0,u-2))).$$

A saturation at $l$ raises the negative cap at $l$ by one. If $l<P$ it also raises the nonnegative cap at $u=l+1$ from $c+l-2$ to $c+l-1$, since exactly one more $n_l$ is strictly below $u$. Here $l\ge2$, so clipping does not interfere. All other caps stay fixed. Different saturations affect distinct entries. Let $g_l$ be the sum of the corresponding changes in $V_2$.

Start with $F_{-1}=F_0=0$. The best gain through rank $l$ is $F_l=\max(F_{l-1},F_{l-2}+g_l)$, because taking $l$ excludes $l-1$. At a forbidden rank use only the first term, and at $l=P$ use only the second. The two preceding values are `prev` and `curr` in the loop. Add $F_h$ to the baseline sum and maximize over $h$.

With leaves, use the two lists from `leaf_caps` for each feasible $h,d$. For a list with $l$ leaves, start with the sum of $V_2$ and add the $l$ largest differences $V_1(r)-V_2(r)$ in the list, even when some are negative. Indeed these are the best possible changes when assigning $l$ ranks to leaves. Use $l=d$ on the negatives and $l=a-d$ on the nonnegatives. This permits every actual assignment. Maximize the combined sum over $h,d$. Call the resulting nonisolate bound $H$.

An isolate with $j>0$ has an ordered link by inheritance. An isolate with positive diagonal also has an ordered link, even when $j=0$. For these use the ordered score plus $4t$ to cover possible exceptions. All other isolates have $j=0$ and can use the unrestricted score. Thus a common isolate bound is

$$I=\max\left(\mathrm{free},\max_{0\le j\le J}\left(4t+wj+\max\mathrm{ordered}(p+1,m-1-j,0)\right)\right).$$

On summing, the forbidden degrees contributed $2fw$. The subtractions at nonisolates are at most $t(3a+4D)$, and the $D$ positive-diagonal isolates already supplied $4tD$. Hence the bound beyond pairs is

$$H+3at+cI-2fw.$$

For each degree count take the minimum of the price bounds from `charge_at` and the coarse bound below. The code may stop trying prices once the value including pairs is at most the running maximum, since further minimization cannot change that maximum. Add the pair weight, maximize over degree counts and include the ordered case with at most one positive eigenvalue. The routine `sharp` can skip a degree count if the sum of pair weight and $a\max_j B_{1j}+b\max_j B_{2j}+c\max_j B_{0j}$ is already covered by its running maximum. This coarse bound allows every vertex its best forbidden degree independently.

### Forbidden edges between negative vertices

At depth 23 with no leaves and $f>0$ we also use a different price for negative vertices. Put $w=\lfloor12Z/20\rfloor$ and $v=\lfloor2Z/20\rfloor$. Continue to use the ordinary price $w$ at nonnegative vertices and isolates. At a negative vertex let $d$ of its $j$ forbidden neighbors be other negatives among the nonisolates. These $d$ vertices were all included in its partner bound before applying the forest inequality. None can actually be a partner. Its nonexceptional cap can thus be reduced from $r$ to $\max(0,r-d)$.

Use `negative` for the negative ranks in the cycle recurrence, replacing $V_2(r)$ there by

$$\max_{j,k,\,0\le d\le j}\left(R_{2j}(k)+vj+(w-v)d-Z\max(0,k-\max(0,r-d))\right).$$

This allows the actual value of $d$. The same exceptional incidence estimate holds with the reduced caps by the same forest argument. Each forbidden edge now supplies at least $w+v$ in rewards. An edge between negatives supplies $2w$ because each endpoint receives the supplement. An edge with just one negative supplies $v+w$, and all other edges supply $2w$. Thus we may subtract $f(w+v)$ in place of $2fw$. The cycle optimization still applies because the new score depends only on the individual rank cap. The code takes the minimum with the ordinary bounds.

Finally `general` takes the smaller of the original degree bound and this refinement for each eligible pair count, then the maximum over pair counts. It skips the refinement when the original bound is already covered by an earlier count. It visits pair counts in order of distance from a starting guess, always covering the full range. All calls to child links increase depth, and the same-depth ordered case uses only the separate ordered recursion.

## Root calculation

A maximum of full support is the only maximum by strict concavity. Otherwise remove the $b$ singleton members and their vertices. Incomparability ensures that all other members avoid those vertices. Use `general(0)` when $b=0$ and the maximum of `ordered(0,51-b,b)` with the retained witnesses when $b=1,2$. Divide by $51!$, round down and add $b$.

| Singletons | Bound including singletons |
| --- | ---: |
| 0 | 31,735,506,741,202 |
| 1 | 5,237,538,921,785 |
| 2 | 3,310,447,085,847 |

Before rounding the zero-singleton value is $119{,}448{,}670{,}848{,}583{,}566{,}592/3{,}763{,}881$. These cases exhaust all possibilities. The upper argument uses strict negative curvature on the active face, nonpositive inward derivatives and positivity along displacements between distinct maxima. Equal inactive payoffs are allowed throughout.

## Credits for max-number-of-ess

The grid construction follows [jaykobdetar #53](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/53). The margin estimate, tree classification, face checks and ordered exchange use [#957](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/957). The separation, subset prices and joint degree method build on [#958](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/958) and [#960](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/960). The incomplete grids use [#962](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/962) and [#964](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/964). The sign restriction comes from [#963](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/963), the first and last large member calculation from [#967](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/967) and the degree split from [#968](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/968).

The proof and verifier adapt the order 38 certificate [#970](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/970), the row reward and exchange savings of [#969](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/969), and the cycle profiles of [#972](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/972). The order-40 proof and verifier [#973](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/973) are a basis of the upper bound, including inherited orders, accumulated forbidden edges and leaf assignments by rank. Order 41 is treated in [#974](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/974). The order-42 certificate [#975](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/975), order-43 certificate [#977](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/977) and order-44 certificate [#978](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/978) precede the supplied order-45 proof and verifier [#980](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/980), which are used in the subsequent orders. The related order-46 result [#981](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/981) also counts supports via row components. The upper proof and code also use the order-47 certificate [#982](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/982). The order-48 certificate [#983](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/983) also uses unequal leaf quotas. The adjacent order 50 is treated in [#986](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/986). The supplied order-49 proof and verifier [#985](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/985) are the direct basis for both bounds here. This calculation uses a new seventeen-column game, counts repeated columns by symmetry, strengthens the exchange count and prices forbidden edges between negative vertices separately.

The proof builds on the grid and joint degree work in [#954](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/954) and [#953](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/953), the singleton forest argument in [#919](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/919), and the earlier link bounds in [#914](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/914). The finite series includes #879 for geometric exclusions, #881 for forbidden pairs, #883 for surviving edges, #888 for degree allocation and refinements in #889, #891, #893, #896, #899, #903, #905, #907, #909 and #911. Other finite constructions include #183, #272, #684 and #932. Related growth work includes #350, #380, #420, #445, #462, #483, #572, #592, #605, #613, #627, #637, #693, #736 and [#952](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/952).

## Replay and cross-checks

Run `python -I run.py` with Python 3.12. The verifier uses integer arithmetic and the standard library, reads no external data and rejects disabled assertions. Its only output matches `claim.json`.

```json
{"interval": ["871548440", "31735506741202"]}
```

A separate calculation using the uncompressed labeled placements gave the same lower count. Using the direct maximum over $j,k$ in place of the two passes in `ranked` and visiting pair counts in descending order gave the same unrounded upper bound.

The offline one-CPU replay in `lts-biology-run:ba0c7bb96b07` with only `run.py` mounted read-only took 12.141 seconds including launch. Its 46 bytes of stdout matched `claim.json` exactly. In a separate instrumented run with the same limits, Python 3.12.16 used 5.613 CPU seconds and 31,980 KiB peak process RSS. Through the lower bound it used 0.890 CPU seconds and 17,772 KiB peak RSS. Both `-O` and `-OO` exited with status 1 and empty stdout.
