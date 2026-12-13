# Escape through the exterior guard set on the honeycomb

This is a partial result on [one firefighter per turn](https://lefttosolve.com/biology/p/hexagonal-grid-firefighter-one-per-turn). I give a simultaneous escape condition for guards in finite holes, allowing arbitrary delays of the later contacts.

Suppose a containment exists. Minimize the number $K$ of final boundary guards and then the cumulative deadline counts lexicographically as below. Let $C$ be the final burn, $B$ its exterior vertex boundary, and $E$ the guards lying in infinite components of the grid with $C$ deleted. Put $I=B\setminus E$. Thus $I$ includes **every** guard with three burned neighbors and can include others. Write $d$ for deadlines and $b$ for **any** feasible assignment of distinct protection turns.

**Result.** Give each interior guard $g$ the closed interval
$$
[b(g),\ d(g)+\operatorname{dist}(g,E)],
$$
using ordinary graph distance. Take any nonempty family $S$ of these guards whose intervals contain a common integer $t$. Then at least $|S|+1$ distinct guards $h\in E$ can be reached from $S$ before their assigned turns by the early walks defined below. All these targets have $b(h)>t$. There is a matching to distinct targets even after duplicating any one source. A separator version gives static routes that share no available vertex, as defined below.

Two consequences concern deadlines alone.

* If $m>0$ interior guards are due in $[D,D+2]$, at least $m+1$ different guards in $E$ are due from $D+4$ onward.
* Fix $k\ge1$. Count guards due in $[D,D+2k+1]$ that lie strictly inside at least $k$ pairwise vertex-disjoint simple cycles of the burned graph. The cycles can be different for different guards. If the count is $m>0$, there are at least $m+1$ distinct guards in $E$ due from $D+2k+3$ onward. In particular one enclosing cycle suffices for a four-turn window with arbitrary delays.

## Relation to previous work

I use the deadline reduction and normal form in thatoneguy006's desk notes [#1722 and #1732](https://lefttosolve.com/api/desk/board?problem=hexagonal-grid-firefighter-one-per-turn&since=1721), also used in [TheBeems #346](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/346). The question comes from npnelson's [#4195](https://lefttosolve.com/api/desk/board?problem=hexagonal-grid-firefighter-one-per-turn&since=4194) and [#4381 and #4385](https://lefttosolve.com/api/desk/board?problem=hexagonal-grid-firefighter-one-per-turn&since=4380). The first gives simultaneous exterior rays for guards satisfying a global distance condition. The others include a single-guard early escape rule and expansion to other guards under delay and slot conditions.

Here an early walk can pass through arbitrarily many **interior guards** and stop only at an exterior guard when successful. This changes the targets and the window condition. I do not remove the slot condition for the original one-step relation in #4385. The result gives no new numerical cutoff over [candidate #4283](https://github.com/npnelson/left-to-solve-biology/blob/d88aced9afdee3e1bcffbb7c9489e31b4876cea6/notes/hexagonal-grid-firefighter-one-per-turn/npnelson-1.md). It is a written proof, with no Lean verdict or claim of noncontainment.

## Setup

For the [catalogue problem](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/a84d25c5621c4f1c416613194da4408ccc15bc2b/problems/hexagonal-grid-firefighter-one-per-turn.json) I use the usual planar honeycomb, for example triples of integers summing to zero or one, adding a coordinate unit at sum zero and subtracting one at sum one. Start from the origin. A feasible finite connected burn $C$ has intrinsic distances $T(x)$ from the origin. Its boundary guards have deadlines
$$
d(g)=1+\min_{x\in C,\ x\sim g}T(x).
$$
A guard must be paid by $d(g)$. Conversely any assignment $1\le b(g)\le d(g)$ with distinct integer turns keeps the fire in $C$ by induction. Unused turns may be spent far away. Equivalently $F(j)=|\{g:d(g)\le j\}|\le j$ for every $j$, by sorting the deadlines. Choose $C$ minimizing $K=|B|$, then minimizing the sequence of counts $F$ lexicographically. For fixed $K$ there are only finitely many possibilities. Each occupied coordinate level is a two-way infinite path with a guard beyond each extreme of the burn on it. Thus each coordinate takes at most $K/2$ values, consecutive and including zero.

We recall why $B$ is independent. If two guards are adjacent, take the later one $w$ with deadline $a$, breaking ties arbitrarily. Add $w$ to the burn at label $a$. Keep an earliest neighbor in $C$ and the adjacent guard. Delete the third neighbor if it is in $C$ with time greater than $a+1$. Retain the origin component. The labels on the retained burn are 1-Lipschitz, and the old path to the earliest neighbor survives. The adjacent guard was already due by $a$. The only possible new or advanced obligation is the third neighbor at time at least $a+1$, replacing $w$ at $a$. Other discarded vertices cannot touch the retained component except at the deletion. This preserves feasibility and improves the chosen minimum. Hence distinct guards have distance at least two.

Let $U$ be the union of infinite components of the complement of $C$. Its complement $H$ is finite, since every component outside $C$ touches $C$ and there are at most $3|C|$ such components. Every edge from $H$ to $U$ lands in $E$, since its endpoint in $H$ must be in $C$.

## Early walks

Start at $g\in I$ at time $d(g)$ and take one edge per turn. Every subsequent vertex must be reached **strictly before** its clock. Use these clocks even when the vertex is another possible source.

| vertex | clock |
| --- | --- |
| $x\in C$ | $T(x)$ |
| $x\in I$ | $d(x)$ |
| $x\in H\setminus(C\cup I)$ | $+\infty$ |
| $h\in E$ | $b(h)$ |

Stop on first reaching $E$. Use only the finite graph on $H\cup E$. Finite prefixes are also allowed, including a zero-step start without testing the starting clock. The use of $d$ on all of $I$ permits a walk to cross a guard whose old slot has already passed. In the exchange those reached interior guards will actually be opened.

## Separator theorem

For the common time $t$ and source family $S$ of the result, call a vertex outside $S$ **available** if it occurs after a positive number of steps of some early walk from $S$ and no such occurrence is before $t$. All reached terminals in $E$ are available, by the distance condition.

Let $R$ be any nonempty subset of $S$. Suppose a set $W$ of available vertices meets every early walk from $R$ to $E$. Then
$$
|W|>|R|.
$$
It suffices to keep in $W$ only vertices that occur as the first hit of $W$ by some such walk. Indeed the trimmed set still meets all the walks and each remaining vertex has a witnessing prefix from $R$. Write $a=\min_{g\in R}d(g)$ and $q=\max(t,a+1)$. Every first hit of $W$ along an early prefix from $R$ occurs at time at least $q$. Each site in $W$ has clock strictly greater than $q$ by its witness.

Assume $|W|\le |R|$. Open all the guards in $R$ and every interior guard reachable from $R$ by an early prefix avoiding $W$. Write $A$ for these guards, including the starting guards. Each has a witnessing prefix avoiding $W$ with arrival at most its deadline. Keep the old guard slots outside $A\cup W$. Assign sites in $W$ distinct slots of $R$, all at most $t$. The new protected set
$$
B'=(B\setminus(A\cup W))\cup W
$$
has size at most $K$.

Here is the safety argument, including returns to the old burn. In the graph with $B'$ removed, follow any path from the origin. At each step $j$ its vertex $x$ satisfies at least one of the following.

1. It is in $C$ and $T(x)\le j$.
2. There is an early prefix from $R$ avoiding $W$ that reaches $x$ by $j$.

The origin has the first property. From that property, a step in $C$ preserves it, and a step out of $C$ must hit an opened guard with deadline at most $j+1$. Its stored witness gives the second property. From the second property, extend the witness by one step using its own arrival time. A step into $C$ either satisfies the strict clock test or gives the first property. A step into an opened guard either satisfies the test or can use that guard's stored witness at time at most its deadline. Any other possible step of the path is to an unguarded vertex of $H$ with infinite clock. It cannot reach $U$ since all of $E$ are protected.

For a final step to a protected vertex, the same two properties give the necessary deadlines.

* From the first property, the arrival is no earlier than the old $T$ on $C$ or the old $d$ on a guard. These suffice for all slots, including reassigned ones in $W$.
* From the second property, consider the extension of the witness. At a site of $W$ it either fails the clock test or is a first hit, in both cases at time at least $q$. At a retained guard outside $W$ it cannot pass the clock test. Passing it would put an interior guard in $A$, or yield an early walk to $E$ missing $W$. Its unchanged slot is therefore safe.

Thus the origin component is finite and feasible. Before time $a$ the burn cannot change, since no opened guard has old deadline below $a$ and no removed burn site has old time at most $a$. At time $a$ a guard of $R$ of deadline $a$ disappears from the boundary, and no new or advanced obligation can arise so soon. Indeed a path through an opened guard takes at least one further step after arriving there at or after $a$. No site of $W$ is needed before $q$. This reduces the number of boundary guards or strictly improves the deadline profile, a contradiction.

## Consequences

For $R\subseteq S$ take as $W$ all terminals of early walks from $R$. These sets are unions of the individual source neighborhoods since the clocks are fixed. The strict inequalities for all nonempty $R$ prove the result by Hall's theorem. A second copy of any one source still satisfies ordinary Hall, since a subset of copies has size at most one more than its number of distinct sources.

For a spatial consequence, let $Q$ be any subset of $H$ containing $S$. Suppose
$$
d(g)+\operatorname{dist}(g,\partial Q)\ge t\qquad (g\in S),
$$
where $\partial Q$ denotes the exterior vertex boundary. The first exits from $Q$ on successful early walks are available. At least $|S|+1$ distinct such exits are necessary. Their clocks are strictly greater than $t$.

There is also a static packing. Take the union of the directed steps of all successful early walks from $S$, with a private start node per source pointing to its possible first steps. Give each available vertex capacity one and every other physical vertex capacity $M=|S|+2$. Join each terminal to a common sink and use capacity $M$ on arcs, including arcs from the private starts. Feed each private start one unit from a super-source, and a chosen one two units. In a cut of capacity less than the total demand, let $R$ be the starts on the source side. After splitting vertices to enforce their capacities, the cut pays the demand of every start outside $R$ and must separate $R$ from the sink by available vertices. If $R$ is nonempty this costs at least $|R|+1$ more by the separator theorem, also impossible. Integral max-flow therefore supplies routes sharing no available vertex. A route in this union can splice walks of different times. This last assertion is about static routes only. The Hall matching above uses actual early walks for each assigned pair.

For the first deadline consequence take $t=D+2$, using independence of the guards. For the second, a guard inside a burned cycle cannot be in $E$. Each path to $E$ must cross that cycle by planarity. A simple path doing so needs at least two cycle vertices, since a single cycle vertex has only one edge off the cycle. Thus the distance is at least $2k+1$ for $k$ disjoint enclosing cycles. Take $t=D+2k+1$. In both cases each terminal arrival from a source due at $d$ along $\ell$ edges has
$$
t\le d+\ell < b(h)\le d(h).
$$
The deadline of every guard has its vertex parity in the bipartite graph. Thus $d(h)\ge d+\ell+2$, giving the stated dates.

Finally one can apply all time cuts at once. Let $J_g$ be the set of integer turns in the interval of $g$. Counting at each time in their union gives
$$
\sum_{g\in I}|J_g|+\left|\bigcup_{g\in I}J_g\right|
\le \sum_{h\in E}(b(h)-1).
$$
Indeed an exterior guard is eligible at most at the positive turns strictly before its slot. The pointwise version keeps the additional restrictions on which targets can be reached.

